#!/usr/bin/env bash
# Stage 05 - SAM to coordinate-sorted, indexed BAM (samtools).
#
# Usage:  bash scripts/bash/05_sort_index_bam.sh
# Env:    SAMPLE_SHEET, ALIGN_OUTPUT, BAM_OUTPUT, THREADS
#
# Next: 06_stringtie_assemble_merge.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/_activate_env.sh" env_qc_align
source "$SCRIPT_DIR/_samples.sh"

THREADS="${THREADS:-8}"
ALIGN_OUTPUT="${ALIGN_OUTPUT:-${RESULTS_DIR:-results}/04_hisat2_sam}"
BAM_OUTPUT="${BAM_OUTPUT:-${RESULTS_DIR:-results}/05_hisat2_bam}"

for id in "${LONGRNA_IDS[@]}"; do
  require_files "$ALIGN_OUTPUT/${id}.sam"
done

mkdir -p "$BAM_OUTPUT"
echo "[INFO] Stage 05: sort and index ${#LONGRNA_IDS[@]} alignments"
echo "[INFO]   input  : $ALIGN_OUTPUT"
echo "[INFO]   output : $BAM_OUTPUT"

for id in "${LONGRNA_IDS[@]}"; do
  echo "[INFO] $id"
  samtools sort -@ "$THREADS" -o "$BAM_OUTPUT/${id}.bam" "$ALIGN_OUTPUT/${id}.sam"
  samtools index -@ "$THREADS" "$BAM_OUTPUT/${id}.bam"
done

echo "[INFO] Stage 05 complete. The SAM files in $ALIGN_OUTPUT can be deleted."
