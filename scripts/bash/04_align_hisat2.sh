#!/usr/bin/env bash
# Stage 04 - genome alignment of the trimmed long-RNA reads (HISAT2).
#
# Builds the index from GENOME_FASTA, or reuses it only if it was built from
# the same genome file (md5 recorded next to the index). Aligns with
# --dta-cufflinks, as in the original run. StringTie's manual recommends
# --dta; --dta-cufflinks applies the same transcript-assembly tailoring and
# also adds the XS strand tag to spliced reads.
#
# Usage:  bash scripts/bash/04_align_hisat2.sh
# Env:    SAMPLE_SHEET, TRIM_OUTPUT, GENOME_FASTA, ALIGN_OUTPUT, THREADS
#
# Next: 05_sort_index_bam.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/_activate_env.sh" env_qc_align
source "$SCRIPT_DIR/_references.sh"
source "$SCRIPT_DIR/_samples.sh"

THREADS="${THREADS:-8}"
TRIM_OUTPUT="${TRIM_OUTPUT:-${RESULTS_DIR:-results}/02_trimmed_fastq}"
ALIGN_OUTPUT="${ALIGN_OUTPUT:-${RESULTS_DIR:-results}/04_hisat2_sam}"
HISAT2_INDEX="${ALIGN_OUTPUT}/hisat2_index"

[ -f "$GENOME_FASTA" ] || {
  echo "[ERROR] genome FASTA not found: $GENOME_FASTA (run stage 00 or set GENOME_FASTA)" >&2; exit 1; }
for id in "${LONGRNA_IDS[@]}"; do
  require_files "$TRIM_OUTPUT/${id}_1_trimmed.fastq.gz" "$TRIM_OUTPUT/${id}_2_trimmed.fastq.gz"
done

mkdir -p "$ALIGN_OUTPUT"
echo "[INFO] Stage 04: HISAT2 on ${#LONGRNA_IDS[@]} paired-end samples"
echo "[INFO]   genome : $GENOME_FASTA"
echo "[INFO]   input  : $TRIM_OUTPUT"
echo "[INFO]   output : $ALIGN_OUTPUT"

genome_md5=$(md5sum "$GENOME_FASTA" | cut -d' ' -f1)
if [ -f "${HISAT2_INDEX}.1.ht2" ] && [ "$(cat "${HISAT2_INDEX}.genome_md5" 2>/dev/null)" = "$genome_md5" ]; then
  echo "[INFO] reusing HISAT2 index built from this genome ($genome_md5)"
else
  echo "[INFO] building HISAT2 index"
  rm -f "${HISAT2_INDEX}".*.ht2 "${HISAT2_INDEX}.genome_md5"
  hisat2-build -p "$THREADS" "$GENOME_FASTA" "$HISAT2_INDEX"
  echo "$genome_md5" > "${HISAT2_INDEX}.genome_md5"
fi

for id in "${LONGRNA_IDS[@]}"; do
  echo "[INFO] $id"
  hisat2 \
    --dta-cufflinks \
    -p "$THREADS" \
    -x "$HISAT2_INDEX" \
    -1 "$TRIM_OUTPUT/${id}_1_trimmed.fastq.gz" \
    -2 "$TRIM_OUTPUT/${id}_2_trimmed.fastq.gz" \
    -S "$ALIGN_OUTPUT/${id}.sam" \
    --summary-file "$ALIGN_OUTPUT/${id}_align_summary.txt"
done

echo "[INFO] Stage 04 complete"
