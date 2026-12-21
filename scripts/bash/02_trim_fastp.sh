#!/usr/bin/env bash
# Stage 02 - adapter and quality trimming of the long-RNA reads (fastp).
#
# Settings, as in the original run:
#   --detect_adapter_for_pe         adapter detection for paired-end reads
#   -f 10 -F 10                     trim 10 bases from the front of R1 and R2
#   -3                              trim the 3' tail
#   --cut_tail_mean_quality 28      tail-trimming quality threshold
#   -q 30                           minimum base quality
#
# Usage:  bash scripts/bash/02_trim_fastp.sh
# Env:    SAMPLE_SHEET, FASTQ_DIR, TRIM_OUTPUT, THREADS, TRIM_FRONT,
#         TRIM_QUALITY, MIN_BASE_QUALITY
#
# Next: 03_qc_trimmed.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/_activate_env.sh" env_qc_align
source "$SCRIPT_DIR/_samples.sh"

THREADS="${THREADS:-8}"
TRIM_OUTPUT="${TRIM_OUTPUT:-${RESULTS_DIR:-results}/02_trimmed_fastq}"
TRIM_FRONT="${TRIM_FRONT:-10}"
TRIM_QUALITY="${TRIM_QUALITY:-28}"
MIN_BASE_QUALITY="${MIN_BASE_QUALITY:-30}"

for id in "${LONGRNA_IDS[@]}"; do
  require_files "$(fastq_path "$id" 1)" "$(fastq_path "$id" 2)"
done

mkdir -p "$TRIM_OUTPUT"
echo "[INFO] Stage 02: fastp on ${#LONGRNA_IDS[@]} paired-end samples"
echo "[INFO]   sample sheet : $SAMPLE_SHEET"
echo "[INFO]   FASTQ dir    : ${FASTQ_DIR:-paths as written in the sheet}"
echo "[INFO]   output       : $TRIM_OUTPUT"
echo "[INFO]   -f/-F $TRIM_FRONT, --cut_tail_mean_quality $TRIM_QUALITY, -q $MIN_BASE_QUALITY"

for id in "${LONGRNA_IDS[@]}"; do
  echo "[INFO] $id"
  fastp \
    -i "$(fastq_path "$id" 1)" \
    -I "$(fastq_path "$id" 2)" \
    -o "$TRIM_OUTPUT/${id}_1_trimmed.fastq.gz" \
    -O "$TRIM_OUTPUT/${id}_2_trimmed.fastq.gz" \
    --detect_adapter_for_pe \
    -f "$TRIM_FRONT" \
    -F "$TRIM_FRONT" \
    -3 \
    --cut_tail_mean_quality "$TRIM_QUALITY" \
    -q "$MIN_BASE_QUALITY" \
    -w "$THREADS" \
    -h "$TRIM_OUTPUT/${id}_fastp.html" \
    -j "$TRIM_OUTPUT/${id}_fastp.json"
done

echo "[INFO] Stage 02 complete"
