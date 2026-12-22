#!/usr/bin/env bash
# Stage 14 - circRNA detection and quantification, CIRIquant branch.
#
# One loop over the kept long-RNA libraries (LONGRNA_KEEP_IDS:
# include_final_analysis = yes in metadata/longRNA_samples.tsv; the four
# excluded libraries are never processed). Per sample: fastp with the
# historical circRNA settings, then CIRIquant.
#
# CIRIquant needs a YAML config. The historical rn8.yml was never supplied, but
# every field in it names something this pipeline already builds, so with no
# --config the stage writes an equivalent one from the active reference and the
# indexes from stages 12b and 04, and prints it. Pass --config to override.
#
# Inputs (fixed paths; every one is checked before the first sample runs):
#   FASTQs           from the sample sheet (fastq_path; FASTQ_DIR overrides
#                    the directory)
#   genome, GTF      _references.sh (stage 00); the genome needs a .fai (12b)
#   BWA index        $REF_DIR/bwa_GRCr8/GRCr8                (stage 12b, prefix)
#   HISAT2 index     $RESULTS_DIR/04_hisat2_sam/hisat2_index (stage 04, prefix)
#
# Outputs:
#   $OUT_DIR/<sample>/<sample>.gtf          CIRIquant circRNA calls (R04 reads it)
#   $OUT_DIR/<sample>/...                   the rest of CIRIquant's output
#   $OUT_DIR/<sample>_fastp.{json,html}
#   $OUT_DIR/ciriquant_GRCr8_<release>.yml  the generated config
#
# Usage:  bash scripts/bash/14_circrna_ciriquant.sh [options]
#         bash scripts/bash/14_circrna_ciriquant.sh --help
# Env:    RESULTS_DIR, OUT_DIR, SCRATCH, SAMPLE_SHEET, FASTQ_DIR, REF_DIR,
#         GENOME_FASTA, GTF_FILE, BWA_INDEX, HISAT_INDEX, CIRIQUANT_CONFIG,
#         THREADS
#
# Next: 15_circrna_ciri_as.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

usage() {
  cat <<'EOF'
Usage: 14_circrna_ciriquant.sh [options]

Every input has a default; no argument is required.

  --config PATH             use this CIRIquant YAML instead of generating one
  --genome-fasta FILE       default: stage 00 primary assembly (GENOME_FASTA)
  --gtf FILE                default: stage 00 Ensembl GTF (GTF_FILE)
  --bwa-index PREFIX        default: $REF_DIR/bwa_GRCr8/GRCr8 (12b)
  --hisat-index PREFIX      default: $RESULTS_DIR/04_hisat2_sam/hisat2_index (04)
  --out-dir DIR             default: $RESULTS_DIR/14_ciriquant
  --threads N               default 30
  --only SAMPLE[,...]       restrict to these kept sample_ids
  --use-circexplorer-prior DIR
                            enable the commented-out variant from the
                            originals: pass each sample's CIRCexplorer2
                            circularRNA_known.txt from DIR (stage 13 output)
                            via --circ/--tool. Only use this if confirmed as
                            what actually produced the deposited tables.

Samples: the include_final_analysis = yes rows of the sample sheet
(SAMPLE_SHEET, default metadata/longRNA_samples.tsv).
EOF
}
case "${1:-}" in --help|-h) usage; exit 0 ;; esac

source "$SCRIPT_DIR/_activate_env.sh" env_circrna
source "$SCRIPT_DIR/_samples.sh"
source "$SCRIPT_DIR/_references.sh"

RES="${RESULTS_DIR:-results}"
OUT_DIR="${OUT_DIR:-$RES/14_ciriquant}"
SCRATCH="${SCRATCH:-}"
BWA_INDEX="${BWA_INDEX:-$REF_DIR/bwa_GRCr8/GRCr8}"
HISAT_INDEX="${HISAT_INDEX:-$RES/04_hisat2_sam/hisat2_index}"
CIRIQUANT_CONFIG="${CIRIQUANT_CONFIG:-}"
THREADS="${THREADS:-30}"
CIRC_PRIOR_DIR=""
ONLY=""

while [ $# -gt 0 ]; do
  case "$1" in
    --config)       CIRIQUANT_CONFIG="$2"; shift 2 ;;
    --genome-fasta) GENOME_FASTA="$2";     shift 2 ;;
    --gtf)          GTF_FILE="$2";         shift 2 ;;
    --bwa-index)    BWA_INDEX="$2";        shift 2 ;;
    --hisat-index)  HISAT_INDEX="$2";      shift 2 ;;
    --out-dir)      OUT_DIR="$2";          shift 2 ;;
    --threads)      THREADS="$2";          shift 2 ;;
    --only)         ONLY="$2";             shift 2 ;;
    --use-circexplorer-prior) CIRC_PRIOR_DIR="$2"; shift 2 ;;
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

prior_file() {
  echo "$CIRC_PRIOR_DIR/${1}_circexplorer_results/${1}_CIRCRNA_circularRNA_known.txt"
}

# --- check every input before any work ----------------------------------------
missing=0
if [ -z "$CIRIQUANT_CONFIG" ]; then
  for f in "$GENOME_FASTA" "$GTF_FILE"; do
    [ -f "$f" ] || { echo "[ERROR] missing: $f" >&2; missing=1; }
  done
  [ -f "${GENOME_FASTA}.fai" ] || { echo "[ERROR] missing: ${GENOME_FASTA}.fai (stage 12b)" >&2; missing=1; }
  [ -s "${BWA_INDEX}.bwt" ]    || { echo "[ERROR] missing BWA index: ${BWA_INDEX}.bwt (stage 12b)" >&2; missing=1; }
  [ -s "${HISAT_INDEX}.1.ht2" ] || { echo "[ERROR] missing HISAT2 index: ${HISAT_INDEX}.1.ht2 (stage 04)" >&2; missing=1; }
else
  [ -f "$CIRIQUANT_CONFIG" ] || { echo "[ERROR] --config not found: $CIRIQUANT_CONFIG" >&2; missing=1; }
fi
for s in "${samples[@]}"; do
  for r in 1 2; do
    f="$(fastq_path "$s" "$r")"
    [ -f "$f" ] || { echo "[ERROR] missing FASTQ for $s R$r: $f" >&2; missing=1; }
  done
  if [ -n "$CIRC_PRIOR_DIR" ]; then
    f="$(prior_file "$s")"
    [ -f "$f" ] || { echo "[ERROR] missing CIRCexplorer2 prior for $s: $f" >&2; missing=1; }
  fi
done
for t in fastp CIRIquant bwa hisat2 stringtie samtools; do
  command -v "$t" >/dev/null 2>&1 || { echo "[ERROR] $t not on PATH (env_circrna)" >&2; missing=1; }
done
[ "$missing" -eq 0 ] || exit 1

mkdir -p "$OUT_DIR" "$SCRATCH"
OUT_DIR="$(cd "$OUT_DIR" && pwd)"
SCRATCH="$(cd "$SCRATCH" && pwd)"
# CIRIquant runs from inside OUT_DIR, so the prior paths must be absolute
[ -n "$CIRC_PRIOR_DIR" ] && CIRC_PRIOR_DIR="$(cd "$CIRC_PRIOR_DIR" && pwd)"

# --- CIRIquant config ------------------------------------------------------------
# The historical /media/storage2/jpablo/CIRIquant/rn8.yml was never supplied.
# Every field in it names something this pipeline already builds, so the config
# is generated rather than demanded.
if [ -z "$CIRIQUANT_CONFIG" ]; then
  CIRIQUANT_CONFIG="$OUT_DIR/ciriquant_GRCr8_${RELEASE}.yml"
  cat > "$CIRIQUANT_CONFIG" <<EOF
# Generated by scripts/bash/14_circrna_ciriquant.sh.
# Replaces the historical rn8.yml, which was never supplied. Schema per the
# CIRIquant cookbook: bwa_index and hisat_index are PREFIXES, not directories,
# and reference.fasta must have a .fai beside it.
name: GRCr8_${RELEASE}
tools:
  bwa: $(command -v bwa)
  hisat2: $(command -v hisat2)
  stringtie: $(command -v stringtie)
  samtools: $(command -v samtools)

reference:
  fasta: ${GENOME_FASTA}
  gtf: ${GTF_FILE}
  bwa_index: ${BWA_INDEX}
  hisat_index: ${HISAT_INDEX}
EOF
  echo "[INFO] wrote the CIRIquant config:"
  sed 's/^/[INFO]   /' "$CIRIQUANT_CONFIG"
fi
CIRIQUANT_CONFIG="$(cd "$(dirname "$CIRIQUANT_CONFIG")" && pwd)/$(basename "$CIRIQUANT_CONFIG")"

echo "[INFO] Stage 14: CIRIquant"
echo "[INFO]   samples : ${samples[*]}"
echo "[INFO]   config  : $CIRIQUANT_CONFIG"
echo "[INFO]   out     : $OUT_DIR"
[ -n "$CIRC_PRIOR_DIR" ] && echo "[INFO]   CIRCexplorer2 prior from: $CIRC_PRIOR_DIR"

for sample in "${samples[@]}"; do
  echo "=============================================================="
  echo "[INFO] sample: $sample"
  r1_gz="$(fastq_path "$sample" 1)"
  r2_gz="$(fastq_path "$sample" 2)"

  work="$SCRATCH/$sample"; rm -rf "$work"; mkdir -p "$work"

  # fastp, historical circRNA settings; fastp reads .gz directly
  echo "[INFO] fastp"
  fastp -i "$r1_gz" -I "$r2_gz" \
        -o "$work/${sample}_1.trimmed.fq" -O "$work/${sample}_2.trimmed.fq" \
        --detect_adapter_for_pe -f 10 -F 10 -3 \
        --cut_tail_mean_quality 28 -q 30 -w 8 \
        --json "$OUT_DIR/${sample}_fastp.json" \
        --html "$OUT_DIR/${sample}_fastp.html"

  extra=()
  if [ -n "$CIRC_PRIOR_DIR" ]; then
    extra=(--circ "$(prior_file "$sample")" --tool CIRCexplorer2)
  fi

  echo "[INFO] CIRIquant"
  ( cd "$OUT_DIR" && CIRIquant -t "$THREADS" \
      -1 "$work/${sample}_1.trimmed.fq" \
      -2 "$work/${sample}_2.trimmed.fq" \
      --config "$CIRIQUANT_CONFIG" \
      -o "$sample" -p "$sample" "${extra[@]}" )

  [ -s "$OUT_DIR/$sample/$sample.gtf" ] || { echo "[ERROR] CIRIquant wrote no $OUT_DIR/$sample/$sample.gtf" >&2; exit 1; }

  # the originals deleted the two large intermediate BAMs
  rm -f "$OUT_DIR/$sample/align/${sample}.sorted.bam" \
        "$OUT_DIR/$sample/circ/${sample}_denovo.sorted.bam"
  rm -rf "$work"
  echo "[INFO] $sample done -> $OUT_DIR/$sample"
done

echo "[INFO] stage 14 complete -> $OUT_DIR"
echo "[INFO] Next: scripts/bash/15_circrna_ciri_as.sh"
