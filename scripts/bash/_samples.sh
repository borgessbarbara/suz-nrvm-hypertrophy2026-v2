#!/usr/bin/env bash
# Long-RNA sample list, read from the sample sheet. Sourced by stages 01-06.
#
# Sets SAMPLE_SHEET (default metadata/longRNA_samples.tsv), LONGRNA_IDS
# (every sample_id in the sheet, in sheet order) and LONGRNA_KEEP_IDS (the
# samples with include_final_analysis = yes, in sheet order). Stages 01-05 run
# on LONGRNA_IDS; stage 06 onward uses LONGRNA_KEEP_IDS.
#
# fastq_path <sample_id> <1|2> prints the path of that read file. With
# FASTQ_DIR set, the file name from the sheet is looked up in FASTQ_DIR;
# without it, the sheet path is used as written.

_SAMPLES_REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
SAMPLE_SHEET="${SAMPLE_SHEET:-$_SAMPLES_REPO/metadata/longRNA_samples.tsv}"
FASTQ_DIR="${FASTQ_DIR:-}"

[ -f "$SAMPLE_SHEET" ] || { echo "[ERROR] sample sheet not found: $SAMPLE_SHEET" >&2; exit 1; }

_sheet_col() {
  awk -F'\t' -v n="$1" 'NR==1{for(i=1;i<=NF;i++) if($i==n){print i; exit}}' "$SAMPLE_SHEET"
}

_C_ID=$(_sheet_col sample_id)
_C_LAYOUT=$(_sheet_col layout)
_C_FQ1=$(_sheet_col fastq_1)
_C_FQ2=$(_sheet_col fastq_2)
for _c in _C_ID _C_LAYOUT _C_FQ1 _C_FQ2; do
  [ -n "${!_c}" ] || { echo "[ERROR] $SAMPLE_SHEET lacks a required column (sample_id, layout, fastq_1, fastq_2)" >&2; exit 1; }
done

_bad_layout=$(awk -F'\t' -v c="$_C_LAYOUT" -v i="$_C_ID" 'NR>1 && $c!="paired-end" {print $i}' "$SAMPLE_SHEET")
[ -z "$_bad_layout" ] || { echo "[ERROR] stages 01-05 expect paired-end libraries; not paired-end: $_bad_layout" >&2; exit 1; }

mapfile -t LONGRNA_IDS < <(awk -F'\t' -v c="$_C_ID" 'NR>1 && $c!="" {print $c}' "$SAMPLE_SHEET")
[ "${#LONGRNA_IDS[@]}" -gt 0 ] || { echo "[ERROR] no samples in $SAMPLE_SHEET" >&2; exit 1; }

_C_KEEP=$(_sheet_col include_final_analysis)
LONGRNA_KEEP_IDS=()
if [ -n "$_C_KEEP" ]; then
  mapfile -t LONGRNA_KEEP_IDS < <(awk -F'\t' -v c="$_C_ID" -v k="$_C_KEEP" 'NR>1 && $c!="" && $k=="yes" {print $c}' "$SAMPLE_SHEET")
fi

# require_keep_ids : stop if the sheet marks no sample include_final_analysis = yes.
require_keep_ids() {
  [ -n "$_C_KEEP" ] || { echo "[ERROR] $SAMPLE_SHEET lacks the include_final_analysis column" >&2; exit 1; }
  [ "${#LONGRNA_KEEP_IDS[@]}" -gt 0 ] || { echo "[ERROR] no sample in $SAMPLE_SHEET has include_final_analysis = yes" >&2; exit 1; }
}

fastq_path() {
  local col; [ "$2" = 1 ] && col="$_C_FQ1" || col="$_C_FQ2"
  local p
  p=$(awk -F'\t' -v c="$_C_ID" -v f="$col" -v id="$1" 'NR>1 && $c==id {print $f; exit}' "$SAMPLE_SHEET")
  if [ -n "$FASTQ_DIR" ]; then p="$FASTQ_DIR/$(basename "$p")"; fi
  echo "$p"
}

# require_files <file>... : stop if any is missing.
require_files() {
  local missing=0 f
  for f in "$@"; do
    [ -f "$f" ] || { echo "[ERROR] missing: $f" >&2; missing=1; }
  done
  [ "$missing" = 0 ] || exit 1
}
