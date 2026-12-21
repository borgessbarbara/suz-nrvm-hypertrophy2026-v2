#!/usr/bin/env bash
# Stage 01 - quality control on the raw long-RNA FASTQ files (FastQC).
#
# Runs on every sample in the long-RNA sheet, excluded libraries included:
# exclusion is applied at quantification and DE, not here.
#
# Usage:  bash scripts/bash/01_qc_raw.sh
# Env:    SAMPLE_SHEET, FASTQ_DIR, QC_OUTPUT, THREADS
#
# Next: 02_trim_fastp.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/_activate_env.sh" env_qc_align
source "$SCRIPT_DIR/_samples.sh"

THREADS="${THREADS:-8}"
QC_OUTPUT="${QC_OUTPUT:-${RESULTS_DIR:-results}/01_fastqc_raw}"

FASTQ_FILES=()
for id in "${LONGRNA_IDS[@]}"; do
  FASTQ_FILES+=("$(fastq_path "$id" 1)" "$(fastq_path "$id" 2)")
done
require_files "${FASTQ_FILES[@]}"

mkdir -p "$QC_OUTPUT"
echo "[INFO] Stage 01: FastQC on ${#LONGRNA_IDS[@]} samples (${#FASTQ_FILES[@]} files)"
echo "[INFO]   sample sheet : $SAMPLE_SHEET"
echo "[INFO]   FASTQ dir    : ${FASTQ_DIR:-paths as written in the sheet}"
echo "[INFO]   output       : $QC_OUTPUT"

fastqc --threads "$THREADS" --outdir "$QC_OUTPUT" "${FASTQ_FILES[@]}"

echo "[INFO] Stage 01 complete"
