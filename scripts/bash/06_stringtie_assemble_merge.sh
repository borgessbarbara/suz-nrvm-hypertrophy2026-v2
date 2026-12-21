#!/usr/bin/env bash
# Stage 06 - transcript assembly and merge (StringTie).
#
# Phase 1 assembles each BAM in reference-guided mode (-G); phase 2 merges the
# per-sample GTFs into one reconstructed transcriptome.
#
# Only the samples with include_final_analysis = yes in the sample sheet are
# assembled and merged (12 of 16), so the transcript catalogue that FEELnc
# classifies and Salmon quantifies contains nothing supported only by the
# excluded libraries. Stages 01-05 still process all 16.
#
# STRINGTIE_EXTRA passes additional flags to phase 1 and defaults to empty,
# which is plain guided assembly as the manuscript Methods describe it. The
# invocation actually used for the GRCr8 run was never recorded; the recorded
# runs used --conservative, and two early ones also -f 0.05 -m 200 -t -s 3.0.
# See docs/OPEN_ISSUES.md before choosing.
#
# Usage:  bash scripts/bash/06_stringtie_assemble_merge.sh
#         STRINGTIE_EXTRA="--conservative" bash scripts/bash/06_stringtie_assemble_merge.sh
# Env:    SAMPLE_SHEET, BAM_OUTPUT, GTF_FILE, STRINGTIE_OUTPUT, STRINGTIE_MERGED,
#         STRINGTIE_EXTRA, THREADS, ENSEMBL_RELEASE
#
# Next: 07_gffcompare.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/_activate_env.sh" env_qc_align
source "$SCRIPT_DIR/_references.sh"
source "$SCRIPT_DIR/_samples.sh"

THREADS="${THREADS:-8}"
BAM_OUTPUT="${BAM_OUTPUT:-${RESULTS_DIR:-results}/05_hisat2_bam}"
STRINGTIE_OUTPUT="${STRINGTIE_OUTPUT:-${RESULTS_DIR:-results}/06_stringtie_assembly}"
STRINGTIE_MERGED="${STRINGTIE_MERGED:-$STRINGTIE_OUTPUT/merged.gtf}"
STRINGTIE_EXTRA="${STRINGTIE_EXTRA:-}"
read -r -a STRINGTIE_EXTRA_ARR <<< "$STRINGTIE_EXTRA"

require_keep_ids
require_files "$GTF_FILE"
for id in "${LONGRNA_KEEP_IDS[@]}"; do
  require_files "$BAM_OUTPUT/${id}.bam"
done

mkdir -p "$STRINGTIE_OUTPUT" "$(dirname "$STRINGTIE_MERGED")"
echo "[INFO] Stage 06: StringTie assembly and merge of ${#LONGRNA_KEEP_IDS[@]} of ${#LONGRNA_IDS[@]} samples (include_final_analysis = yes)"
echo "[INFO]   samples       : ${LONGRNA_KEEP_IDS[*]}"
echo "[INFO]   reference GTF : $GTF_FILE"
echo "[INFO]   input         : $BAM_OUTPUT"
echo "[INFO]   output        : $STRINGTIE_OUTPUT"
echo "[INFO]   extra flags   : ${STRINGTIE_EXTRA:-<none>}"

# Phase 1: per-sample guided assembly
GTF_MERGE_LIST="$STRINGTIE_OUTPUT/merge_list.txt"
: > "$GTF_MERGE_LIST"
for id in "${LONGRNA_KEEP_IDS[@]}"; do
  echo "[INFO] assembling $id"
  stringtie \
    -p "$THREADS" \
    -G "$GTF_FILE" \
    ${STRINGTIE_EXTRA_ARR[@]+"${STRINGTIE_EXTRA_ARR[@]}"} \
    -o "$STRINGTIE_OUTPUT/${id}.gtf" \
    "$BAM_OUTPUT/${id}.bam"
  echo "$STRINGTIE_OUTPUT/${id}.gtf" >> "$GTF_MERGE_LIST"
done

# Phase 2: merge the per-sample GTFs listed above (this run's only)
echo "[INFO] merging ${#LONGRNA_KEEP_IDS[@]} GTFs (list: $GTF_MERGE_LIST)"
stringtie \
  --merge \
  -G "$GTF_FILE" \
  -p "$THREADS" \
  -o "$STRINGTIE_MERGED" \
  "$GTF_MERGE_LIST"

require_files "$STRINGTIE_MERGED"
echo "[INFO] Stage 06 complete. Merged GTF: $STRINGTIE_MERGED"
