#!/usr/bin/env bash
# Stage 03 - quality control on the trimmed long-RNA reads (FastQC).
#
# Reads the stage 02 files of the samples in the sheet, for comparison
# against the stage 01 reports.
#
# Usage:  bash scripts/bash/03_qc_trimmed.sh
# Env:    SAMPLE_SHEET, TRIM_OUTPUT, QC_TRIMMED, THREADS
#
# Next: 04_align_hisat2.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/_activate_env.sh" env_qc_align
source "$SCRIPT_DIR/_samples.sh"

THREADS="${THREADS:-8}"
TRIM_OUTPUT="${TRIM_OUTPUT:-${RESULTS_DIR:-results}/02_trimmed_fastq}"
QC_TRIMMED="${QC_TRIMMED:-${RESULTS_DIR:-results}/03_fastqc_trimmed}"

FASTQ_FILES=()
for id in "${LONGRNA_IDS[@]}"; do
  FASTQ_FILES+=("$TRIM_OUTPUT/${id}_1_trimmed.fastq.gz" "$TRIM_OUTPUT/${id}_2_trimmed.fastq.gz")
done
require_files "${FASTQ_FILES[@]}"

mkdir -p "$QC_TRIMMED"
echo "[INFO] Stage 03: FastQC on ${#FASTQ_FILES[@]} trimmed files"
echo "[INFO]   input  : $TRIM_OUTPUT"
echo "[INFO]   output : $QC_TRIMMED"

fastqc --threads "$THREADS" --outdir "$QC_TRIMMED" "${FASTQ_FILES[@]}"

echo "[INFO] Stage 03 complete"
