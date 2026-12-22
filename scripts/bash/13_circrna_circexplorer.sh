#!/usr/bin/env bash
# Stage 13 - circRNA detection, CIRCexplorer2/CLEAR branch.
#
# One loop over the kept long-RNA libraries (LONGRNA_KEEP_IDS:
# include_final_analysis = yes in metadata/longRNA_samples.tsv; the four
# excluded libraries are never processed). Per sample:
#   1. fastp on the raw reads, with the historical circRNA settings
#   2. HISAT2 mapping with CLEAR's settings -> align.bam (mapped, sorted,
#      indexed) and unmapped.fq
#   3. STAR chimeric detection on unmapped.fq
#   4. CIRCexplorer2 parse and annotate
#   5. CLEAR circ_quant (FPBcirc, FPBlinear, CIRCscore)
#
# Step 2 replaces the original's CLEAR/src/run3.py, a lab-local file that was
# never supplied (upstream CLEAR has only src/run.py, which also requires a
# TopHat-Fusion index). The HISAT2 arguments are copied from CLEAR run.py's
# hisat_align(); known splice sites come from the Ensembl GTF through
# hisat2_extract_splice_sites.py, as run.py does. See
# docs/CHANGES_FROM_ORIGINALS.md, Stage 13.
#
# Inputs (fixed paths; every one is checked before the first sample runs):
#   FASTQs           from the sample sheet (fastq_path; FASTQ_DIR overrides
#                    the directory)
#   genome, GTF      _references.sh (stage 00)
#   refFlat          $REF_DIR/GRCr8.<release>.refflat.txt   (stage 12b)
#   STAR index       $REF_DIR/STAR_GRCr8_<release>/          (stage 12b)
#   HISAT2 index     $RESULTS_DIR/04_hisat2_sam/hisat2_index (stage 04, prefix)
#
# Outputs, per sample, in $OUT_DIR/<sample>_circexplorer_results/:
#   <sample>_CIRCRNA_circularRNA_known.txt   CIRCexplorer2 annotate (R04 reads it)
#   <sample>_back_spliced_junction.bed       CIRCexplorer2 parse
#   <sample>_quant.txt                       CLEAR circ_quant
#   *.log
# and $OUT_DIR/<sample>_fastp.{json,html}.
#
# Usage:  bash scripts/bash/13_circrna_circexplorer.sh [options]
#         bash scripts/bash/13_circrna_circexplorer.sh --help
# Env:    RESULTS_DIR, OUT_DIR, SCRATCH, SAMPLE_SHEET, FASTQ_DIR, REF_DIR,
#         GENOME_FASTA, GTF_FILE, REFFLAT, STAR_INDEX, HISAT_INDEX, THREADS,
#         HISAT_THREADS
#
# Next: 14_circrna_ciriquant.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

usage() {
  cat <<'EOF'
Usage: 13_circrna_circexplorer.sh [options]

Every input has a default; no argument is required.

  --genome-fasta FILE   default: stage 00 primary assembly (GENOME_FASTA)
  --gtf FILE            default: stage 00 Ensembl GTF (GTF_FILE); used for
                        HISAT2 known splice sites
  --refflat FILE        default: $REF_DIR/GRCr8.<release>.refflat.txt (12b)
  --star-index DIR      default: $REF_DIR/STAR_GRCr8_<release> (12b)
  --hisat-index PREFIX  default: $RESULTS_DIR/04_hisat2_sam/hisat2_index (04)
  --out-dir DIR         default: $RESULTS_DIR/13_circexplorer
  --threads N           STAR threads (default 20)
  --hisat-threads N     HISAT2 threads (default 30, as the original run3.py call)
  --only SAMPLE[,...]   restrict to these kept sample_ids

Samples: the include_final_analysis = yes rows of the sample sheet
(SAMPLE_SHEET, default metadata/longRNA_samples.tsv).
EOF
}
case "${1:-}" in --help|-h) usage; exit 0 ;; esac

source "$SCRIPT_DIR/_activate_env.sh" env_circrna
source "$SCRIPT_DIR/_samples.sh"
source "$SCRIPT_DIR/_references.sh"

RES="${RESULTS_DIR:-results}"
OUT_DIR="${OUT_DIR:-$RES/13_circexplorer}"
SCRATCH="${SCRATCH:-}"
REFFLAT="${REFFLAT:-$REF_DIR/GRCr8.${RELEASE}.refflat.txt}"
STAR_INDEX="${STAR_INDEX:-$REF_DIR/STAR_GRCr8_${RELEASE}}"
HISAT_INDEX="${HISAT_INDEX:-$RES/04_hisat2_sam/hisat2_index}"
THREADS="${THREADS:-20}"
HISAT_THREADS="${HISAT_THREADS:-30}"
ONLY=""

while [ $# -gt 0 ]; do
  case "$1" in
    --genome-fasta)  GENOME_FASTA="$2";  shift 2 ;;
    --gtf)           GTF_FILE="$2";      shift 2 ;;
    --refflat)       REFFLAT="$2";       shift 2 ;;
    --star-index)    STAR_INDEX="$2";    shift 2 ;;
    --hisat-index)   HISAT_INDEX="$2";   shift 2 ;;
    --out-dir)       OUT_DIR="$2";       shift 2 ;;
    --threads)       THREADS="$2";       shift 2 ;;
    --hisat-threads) HISAT_THREADS="$2"; shift 2 ;;
    --only)          ONLY="$2";          shift 2 ;;
    *) echo "[ERROR] unknown argument: $1" >&2; usage >&2; exit 1 ;;
  esac
done
SCRATCH="${SCRATCH:-$OUT_DIR/scratch}"

# --- samples: kept libraries only ---------------------------------------------
require_keep_ids
samples=("${LONGRNA_KEEP_IDS[@]}")
if [ -n "$ONLY" ]; then
  IFS=',' read -r -a want <<<"$ONLY"
  samples=()
  for w in "${want[@]}"; do
    hit=0
    for k in "${LONGRNA_KEEP_IDS[@]}"; do [ "$w" = "$k" ] && hit=1; done
    [ "$hit" = 1 ] || { echo "[ERROR] --only: $w is not a kept sample (include_final_analysis = yes)" >&2; exit 1; }
    samples+=("$w")
  done
fi

# --- check every input before any work ----------------------------------------
missing=0
for f in "$GENOME_FASTA" "$GTF_FILE" "$REFFLAT" "$STAR_INDEX/SA" "${HISAT_INDEX}.1.ht2"; do
  [ -f "$f" ] || { echo "[ERROR] missing: $f" >&2; missing=1; }
done
for s in "${samples[@]}"; do
  for r in 1 2; do
    f="$(fastq_path "$s" "$r")"
    [ -f "$f" ] || { echo "[ERROR] missing FASTQ for $s R$r: $f" >&2; missing=1; }
  done
done
for t in fastp hisat2 hisat2_extract_splice_sites.py samtools STAR CIRCexplorer2 circ_quant; do
  command -v "$t" >/dev/null 2>&1 || { echo "[ERROR] $t not on PATH (env_circrna)" >&2; missing=1; }
done
if [ "$missing" -ne 0 ]; then
  echo "[ERROR] stage 12b builds the refFlat and STAR index, stage 04 the HISAT2 index." >&2
  exit 1
fi

mkdir -p "$OUT_DIR" "$SCRATCH"
OUT_DIR="$(cd "$OUT_DIR" && pwd)"
SCRATCH="$(cd "$SCRATCH" && pwd)"

echo "[INFO] Stage 13: CIRCexplorer2/CLEAR"
echo "[INFO]   samples : ${samples[*]}"
echo "[INFO]   genome  : $GENOME_FASTA"
echo "[INFO]   GTF     : $GTF_FILE"
echo "[INFO]   refFlat : $REFFLAT"
echo "[INFO]   STAR    : $STAR_INDEX"
echo "[INFO]   HISAT2  : $HISAT_INDEX"
echo "[INFO]   out     : $OUT_DIR"

# Known splice sites, once for all samples (run.py rebuilt them per sample).
SPLICE_SITES="$SCRATCH/splice_sites.txt"
hisat2_extract_splice_sites.py "$GTF_FILE" > "$SPLICE_SITES"
[ -s "$SPLICE_SITES" ] || { echo "[ERROR] no splice sites extracted from $GTF_FILE" >&2; exit 1; }

for sample in "${samples[@]}"; do
  echo "=============================================================="
  echo "[INFO] sample: $sample"
  r1_gz="$(fastq_path "$sample" 1)"
  r2_gz="$(fastq_path "$sample" 2)"

  work="$SCRATCH/$sample"
  rm -rf "$work"; mkdir -p "$work"
  sdir="$OUT_DIR/${sample}_circexplorer_results"
  mkdir -p "$sdir"

  # 1. fastp, historical circRNA settings; fastp reads .gz directly
  echo "[INFO] fastp"
  fastp -i "$r1_gz" -I "$r2_gz" \
        -o "$work/${sample}_1.trimmed.fq" -O "$work/${sample}_2.trimmed.fq" \
        --detect_adapter_for_pe -f 10 -F 10 -3 \
        --cut_tail_mean_quality 28 -q 30 -w 8 \
        --json "$OUT_DIR/${sample}_fastp.json" \
        --html "$OUT_DIR/${sample}_fastp.html"

  # 2. HISAT2 with CLEAR run.py's arguments (paired-end, known splice sites)
  echo "[INFO] HISAT2 (CLEAR settings)"
  hdir="$work/hisat"; mkdir -p "$hdir"
  hisat2 --no-softclip --score-min L,-16,0 --mp 7,7 --rfg 0,7 --rdg 0,7 \
         --dta -k 1 --max-seeds 20 -p "$HISAT_THREADS" -x "$HISAT_INDEX" \
         --known-splicesite-infile "$SPLICE_SITES" \
         -1 "$work/${sample}_1.trimmed.fq" -2 "$work/${sample}_2.trimmed.fq" \
         2> "$sdir/${sample}_hisat2.log" \
    | samtools view -b -o "$hdir/raw.bam" -
  rm -f "$work/${sample}_1.trimmed.fq" "$work/${sample}_2.trimmed.fq"
  # run.py writes every unmapped record to one FASTQ under its bare read name
  # (no /1 /2), and keeps the mapped records as a sorted, indexed BAM.
  samtools fastq -n -f 4 "$hdir/raw.bam" > "$hdir/unmapped.fq"
  samtools view -b -F 4 "$hdir/raw.bam" \
    | samtools sort -@ "$THREADS" -o "$hdir/align.bam" -
  samtools index "$hdir/align.bam"
  rm -f "$hdir/raw.bam"
  [ -s "$hdir/unmapped.fq" ] || { echo "[ERROR] no unmapped reads for $sample" >&2; exit 1; }

  # 3. STAR chimeric detection on the unmapped reads
  echo "[INFO] STAR (chimeric detection)"
  prefix="$work/${sample}_CIRCRNA_"
  STAR --chimSegmentMin 10 --runThreadN "$THREADS" \
       --genomeDir "$STAR_INDEX" --readFilesIn "$hdir/unmapped.fq" \
       --outFileNamePrefix "$prefix"

  # 4. CIRCexplorer2; -b names the junction file, so nothing lands in the CWD
  echo "[INFO] CIRCexplorer2 parse"
  bsj="$sdir/${sample}_back_spliced_junction.bed"
  rm -f "$bsj"
  CIRCexplorer2 parse -t STAR -b "$bsj" "${prefix}Chimeric.out.junction" \
    > "$sdir/${sample}_CIRCexplorer2_parse.log"
  [ -f "$bsj" ] || { echo "[ERROR] CIRCexplorer2 parse wrote no $bsj" >&2; exit 1; }

  echo "[INFO] CIRCexplorer2 annotate"
  CIRCexplorer2 annotate -r "$REFFLAT" -g "$GENOME_FASTA" -b "$bsj" \
    -o "$sdir/${sample}_CIRCRNA_circularRNA_known.txt" \
    > "$sdir/${sample}_CIRCRNA_CIRCexplorer2_annotate.log"

  # 5. CLEAR circ_quant (installed console script), original arguments
  echo "[INFO] CLEAR circ_quant"
  circ_quant -c "$sdir/${sample}_CIRCRNA_circularRNA_known.txt" \
             -b "$hdir/align.bam" -t -r "$REFFLAT" \
             -o "$sdir/${sample}_quant.txt"

  # the originals removed the large STAR output; keep that behaviour
  rm -rf "$work"
  echo "[INFO] $sample done -> $sdir"
done

echo "[INFO] stage 13 complete -> $OUT_DIR"
echo "[INFO] Next: scripts/bash/14_circrna_ciriquant.sh"
