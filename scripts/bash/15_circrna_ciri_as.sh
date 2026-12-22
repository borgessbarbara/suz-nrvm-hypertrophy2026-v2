#!/usr/bin/env bash
# Stage 15 - circRNA structure reconstruction (BWA-MEM, CIRI2, CIRI-AS).
#
# One loop over the kept long-RNA libraries (LONGRNA_KEEP_IDS:
# include_final_analysis = yes in metadata/longRNA_samples.tsv; the four
# excluded libraries are never processed). Per sample: fastp, bwa mem, CIRI2,
# CIRI-AS.
#
# The original loop was `for m in {13..16}` (SQ13-SQ16 only). Widened by
# decision (B. Borges, 14 Oct 2026; docs/OPEN_ISSUES.md §7.3) to every sample
# in the analysis, which since 2 Nov 2026 means the 12 kept libraries.
#
# The fastp settings differ from stages 13 and 14: this branch adds
# -b 140 -B 140 -l 140, trimming to and keeping only 140 bp reads for CIRI-AS.
#
# Inputs (fixed paths; every one is checked before the first sample runs):
#   FASTQs           from the sample sheet (fastq_path; FASTQ_DIR overrides
#                    the directory)
#   genome, GTF      _references.sh (stage 00)
#   BWA index        $REF_DIR/bwa_GRCr8/GRCr8 (stage 12b, prefix)
#   CIRI2, CIRI-AS   bioconda packages ciri2 2.0.6 and ciri-as 1.2 (env_circrna)
#
# Outputs, in $OUT_DIR:
#   sam_bwa_alignment/<sample>.sam
#   CIRI2_results/<sample>.ciri
#   AS_results/<sample>.ASout*        CIRI-AS output (R04b reads it)
#   <sample>_fastp.{json,html}
#
# Usage:  bash scripts/bash/15_circrna_ciri_as.sh [options]
#         bash scripts/bash/15_circrna_ciri_as.sh --help
# Env:    RESULTS_DIR, OUT_DIR, SCRATCH, SAMPLE_SHEET, FASTQ_DIR, REF_DIR,
#         GENOME_FASTA, GTF_FILE, BWA_INDEX, CIRI2_PL, CIRI_AS_PL, THREADS,
#         BWA_MIN_SCORE
#
# Next: Rscript scripts/R/04_circRNA_annotation_merge.R

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

usage() {
  cat <<'EOF'
Usage: 15_circrna_ciri_as.sh [options]

Every input has a default; no argument is required.

  --genome-fasta FILE   default: stage 00 primary assembly (GENOME_FASTA)
  --gtf FILE            default: stage 00 Ensembl GTF (GTF_FILE)
  --bwa-index PREFIX    default: $REF_DIR/bwa_GRCr8/GRCr8 (12b)
  --ciri2 PATH          CIRI2     (default: found on PATH, env_circrna)
  --ciri-as PATH        CIRI-AS   (default: found on PATH, env_circrna)
  --out-dir DIR         default: $RESULTS_DIR/15_ciri_as
  --threads N           default 20
  --bwa-min-score N     bwa mem -T (default 19, as in the original)
  --only SAMPLE[,...]   restrict to these kept sample_ids; pass
                        SQ13_ln,SQ14_ln,SQ15_ln,SQ16_ln to reproduce the
                        original four-sample loop

Samples: the include_final_analysis = yes rows of the sample sheet
(SAMPLE_SHEET, default metadata/longRNA_samples.tsv).
EOF
}
case "${1:-}" in --help|-h) usage; exit 0 ;; esac

source "$SCRIPT_DIR/_activate_env.sh" env_circrna
source "$SCRIPT_DIR/_samples.sh"
source "$SCRIPT_DIR/_references.sh"

RES="${RESULTS_DIR:-results}"
OUT_DIR="${OUT_DIR:-$RES/15_ciri_as}"
SCRATCH="${SCRATCH:-}"
BWA_INDEX="${BWA_INDEX:-$REF_DIR/bwa_GRCr8/GRCr8}"
CIRI2_PL="${CIRI2_PL:-}"
CIRI_AS_PL="${CIRI_AS_PL:-}"
THREADS="${THREADS:-20}"
BWA_MIN_SCORE="${BWA_MIN_SCORE:-19}"   # the original's -T 19
ONLY=""

while [ $# -gt 0 ]; do
  case "$1" in
    --genome-fasta)  GENOME_FASTA="$2";  shift 2 ;;
    --gtf)           GTF_FILE="$2";      shift 2 ;;
    --bwa-index)     BWA_INDEX="$2";     shift 2 ;;
    --ciri2)         CIRI2_PL="$2";      shift 2 ;;
    --ciri-as)       CIRI_AS_PL="$2";    shift 2 ;;
    --out-dir)       OUT_DIR="$2";       shift 2 ;;
    --threads)       THREADS="$2";       shift 2 ;;
    --bwa-min-score) BWA_MIN_SCORE="$2"; shift 2 ;;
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

# --- CIRI2 / CIRI-AS ------------------------------------------------------------
# The bioconda wrappers' names have varied across releases; try the known
# spellings in turn.
find_tool() {
  local out="" c
  for c in "$@"; do
    out="$(command -v "$c" 2>/dev/null)" && { echo "$out"; return 0; }
  done
  return 1
}
missing=0
if [ -z "$CIRI2_PL" ]; then
  CIRI2_PL="$(find_tool CIRI2.pl CIRI2 ciri2)" || {
    echo "[ERROR] CIRI2 not found on PATH (bioconda ciri2, env_circrna); or pass --ciri2" >&2; missing=1; }
fi
if [ -z "$CIRI_AS_PL" ]; then
  CIRI_AS_PL="$(find_tool CIRI_AS.pl CIRI_AS_v1.2.pl CIRI_AS ciri-as)" || {
    echo "[ERROR] CIRI-AS not found on PATH (bioconda ciri-as, env_circrna); or pass --ciri-as" >&2; missing=1; }
fi

# A bioconda install may expose a wrapper rather than the raw .pl, and
# `perl <wrapper>` would fail. Run a .pl through perl, anything else directly.
run_perl_tool() {
  local tool="$1"; shift
  case "$tool" in
    *.pl) perl "$tool" "$@" ;;
    *)    "$tool" "$@" ;;
  esac
}

# --- check every input before any work ----------------------------------------
for f in "$GENOME_FASTA" "$GTF_FILE"; do
  [ -f "$f" ] || { echo "[ERROR] missing: $f" >&2; missing=1; }
done
[ -s "${BWA_INDEX}.bwt" ] || { echo "[ERROR] missing BWA index: ${BWA_INDEX}.bwt (stage 12b)" >&2; missing=1; }
for s in "${samples[@]}"; do
  for r in 1 2; do
    f="$(fastq_path "$s" "$r")"
    [ -f "$f" ] || { echo "[ERROR] missing FASTQ for $s R$r: $f" >&2; missing=1; }
  done
done
for t in fastp bwa perl; do
  command -v "$t" >/dev/null 2>&1 || { echo "[ERROR] $t not on PATH (env_circrna)" >&2; missing=1; }
done
[ "$missing" -eq 0 ] || exit 1

mkdir -p "$OUT_DIR/CIRI2_results" "$OUT_DIR/AS_results" "$OUT_DIR/sam_bwa_alignment" "$SCRATCH"
OUT_DIR="$(cd "$OUT_DIR" && pwd)"
SCRATCH="$(cd "$SCRATCH" && pwd)"

echo "[INFO] Stage 15: BWA-MEM, CIRI2, CIRI-AS"
echo "[INFO]   samples : ${samples[*]}"
echo "[INFO]   CIRI2   : $CIRI2_PL"
echo "[INFO]   CIRI-AS : $CIRI_AS_PL"
echo "[INFO]   BWA     : $BWA_INDEX"
echo "[INFO]   out     : $OUT_DIR"

for sample in "${samples[@]}"; do
  echo "=============================================================="
  echo "[INFO] sample: $sample"
  r1_gz="$(fastq_path "$sample" 1)"
  r2_gz="$(fastq_path "$sample" 2)"

  work="$SCRATCH/$sample"; rm -rf "$work"; mkdir -p "$work"

  # NOTE the extra -b/-B/-l 140 relative to stages 13 and 14; fastp reads .gz
  echo "[INFO] fastp"
  fastp -i "$r1_gz" -I "$r2_gz" \
        -o "$work/${sample}_1.trimmed.fq" -O "$work/${sample}_2.trimmed.fq" \
        --detect_adapter_for_pe -f 10 -F 10 -3 \
        --cut_tail_mean_quality 28 -q 30 -w 8 -b 140 -B 140 -l 140 \
        --json "$OUT_DIR/${sample}_fastp.json" \
        --html "$OUT_DIR/${sample}_fastp.html"

  sam="$OUT_DIR/sam_bwa_alignment/${sample}.sam"
  ciri="$OUT_DIR/CIRI2_results/${sample}.ciri"

  # bwa mem takes the index PREFIX, not the FASTA. The original passed the
  # FASTA because its index had been built in place; stage 12b builds with
  # -p "$BWA_INDEX", so the prefix is what matches here.
  echo "[INFO] bwa mem -T $BWA_MIN_SCORE"
  bwa mem -t "$THREADS" -T "$BWA_MIN_SCORE" "$BWA_INDEX" \
      "$work/${sample}_1.trimmed.fq" "$work/${sample}_2.trimmed.fq" > "$sam"
  rm -f "$work/${sample}_1.trimmed.fq" "$work/${sample}_2.trimmed.fq"

  # CIRI2 is a prerequisite, not an alternative: CIRI-AS takes its .ciri call
  # set through -C and reconstructs structure only for circles CIRI2 found.
  echo "[INFO] CIRI2"
  run_perl_tool "$CIRI2_PL" -I "$sam" -O "$ciri" -F "$GENOME_FASTA" -A "$GTF_FILE" -T "$THREADS"
  [ -s "$ciri" ] || { echo "[ERROR] CIRI2 wrote no $ciri" >&2; exit 1; }

  echo "[INFO] CIRI-AS"
  run_perl_tool "$CIRI_AS_PL" -S "$sam" -C "$ciri" -F "$GENOME_FASTA" -A "$GTF_FILE" \
       -T "$THREADS" -O "$OUT_DIR/AS_results/${sample}.ASout" -D yes

  rm -rf "$work"
  echo "[INFO] $sample done"
done

echo "[INFO] stage 15 complete -> $OUT_DIR"
echo "[INFO] Next: Rscript scripts/R/04_circRNA_annotation_merge.R"
