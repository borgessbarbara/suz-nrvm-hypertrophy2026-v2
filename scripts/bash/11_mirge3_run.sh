#!/usr/bin/env bash
# Stage 11 - small-RNA/miRNA quantification (miRge3.0).
#
# One miRge3.0 run per time point, each on the six kept small-RNA libraries of
# that time point (include_final_analysis = yes: 3 Control + 3 NE), against the
# rat miRBase library (-lib, -on rat, -db mirbase). The surviving 24 h command
# (archive/resource_recovery_v1_original/commands/miRge_24h_original_command_notes.txt,
# archive/raw_scripts_original/miRge_scripts/miRge_3.txt): eight libraries,
# adapters AGATCGGAAGAGCACACGTCT / GTTCAGAGTTCTACAGTCCGACGATC, -dex, -mEC) ran
# on all eight libraries; here the four excluded libraries (SQ5_mi, SQ6_mi,
# SQ3_mi, SQ4_mi) are never quantified (B. Borges, 22 Dec 2026).
#
# The 6 h command was never recovered. The 6 h run here is RECONSTRUCTED from
# the 24 h one, with the 6 h library names - the same reconstruction as
# archive/resource_recovery_v1_original/commands/miRge_6h_RECONSTRUCTED_TEMPLATE_NOT_ORIGINAL.sh.
#
# Libraries come from the small-RNA sample sheet, so no sample ID is written
# here.
#
# -dex (miRge3.0's own DESeq2) is OFF by default (MIRGE_DEX=0; B. Borges,
# 22 Dec 2026): its output is not used downstream - R03 runs DESeq2 - and its
# -mdt metadata file was never recovered. MIRGE_DEX=1 turns it on, writing
# DESmetadata_<tp>.csv from the sample sheet (sample, group; one row per kept
# library, in -s order).
#
# Outputs, per time point <tp> in {6h, 24h}:
#   $MIRGE_OUTPUT/<tp>/miRge.<timestamp>/     miRge3.0's own run directory
#   $MIRGE_OUTPUT/<tp>/DESmetadata_<tp>.csv   -mdt file (MIRGE_DEX=1 only)
#   $MIRGE_OUTPUT/miR.Counts_<tp>_3v3.csv     copy of that run's miR.Counts.csv
#                                             (the file R03 reads)
#
# Runs in its own conda environment (env_mirge).
#
# Usage:  bash scripts/bash/11_mirge3_run.sh
# Env:    SMALLRNA_SAMPLE_SHEET, SMALLRNA_FASTQ_DIR, MIRGE_LIB, MIRGE_OUTPUT,
#         MIRGE_ORGANISM, MIRGE_DB, ADAPTER_3, ADAPTER_G, MIRGE_DEX, THREADS
#
# Next: R03 (scripts/R/03_mirna_deseq2.R), then 12_intarna_run.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"

if [ "${1:-}" = "--help" ] || [ "${1:-}" = "-h" ]; then
  sed -n '2,38p' "$0"; exit 0
fi

source "$SCRIPT_DIR/_activate_env.sh" env_mirge

SMALLRNA_SAMPLE_SHEET="${SMALLRNA_SAMPLE_SHEET:-$REPO_ROOT/metadata/smallRNA_samples.tsv}"
SMALLRNA_FASTQ_DIR="${SMALLRNA_FASTQ_DIR:-}"
MIRGE_LIB="${MIRGE_LIB:-$REPO_ROOT/references/miRge3_Lib}"
MIRGE_OUTPUT="${MIRGE_OUTPUT:-${RESULTS_DIR:-results}/11_mirge3_output}"
MIRGE_ORGANISM="${MIRGE_ORGANISM:-rat}"
MIRGE_DB="${MIRGE_DB:-mirbase}"
ADAPTER_3="${ADAPTER_3:-AGATCGGAAGAGCACACGTCT}"
ADAPTER_G="${ADAPTER_G:-GTTCAGAGTTCTACAGTCCGACGATC}"
MIRGE_DEX="${MIRGE_DEX:-0}"
THREADS="${THREADS:-8}"

[ -f "$SMALLRNA_SAMPLE_SHEET" ] || { echo "[ERROR] sample sheet not found: $SMALLRNA_SAMPLE_SHEET" >&2; exit 1; }
[ -n "$SMALLRNA_FASTQ_DIR" ] && [ -d "$SMALLRNA_FASTQ_DIR" ] || {
  echo "[ERROR] set SMALLRNA_FASTQ_DIR to the directory holding the *_mi.fastq.gz files" >&2; exit 1; }
[ -n "$MIRGE_LIB" ] && [ -d "$MIRGE_LIB" ] || {
  echo "[ERROR] miRge3.0 library not found at $MIRGE_LIB; run stage 00 or set MIRGE_LIB" >&2; exit 1; }

# require_files <file>... : stop if any is missing.
require_files() {
  local missing=0 f
  for f in "$@"; do [ -f "$f" ] || { echo "[ERROR] FASTQ not found: $f" >&2; missing=1; }; done
  [ "$missing" = 0 ] || exit 1
}

mkdir -p "$MIRGE_OUTPUT"

echo "[INFO] miRge3.0 stage 11"
echo "[INFO]   sample sheet : $SMALLRNA_SAMPLE_SHEET"
echo "[INFO]   FASTQ dir    : $SMALLRNA_FASTQ_DIR"
echo "[INFO]   library      : $MIRGE_LIB  (-on $MIRGE_ORGANISM -db $MIRGE_DB)"
echo "[INFO]   output       : $MIRGE_OUTPUT"
echo "[INFO]   -dex         : $([ "$MIRGE_DEX" = 1 ] && echo on || echo off)"

# Column positions from the header, so a reordered sheet still works.
col() { awk -F'\t' -v n="$1" 'NR==1{for(i=1;i<=NF;i++) if($i==n){print i; exit}}' "$SMALLRNA_SAMPLE_SHEET"; }
C_ID=$(col sample_id); C_TIME=$(col time); C_TRT=$(col treatment); C_FQ=$(col fastq)
C_KEEP=$(col include_final_analysis)
for c in C_ID C_TIME C_TRT C_FQ C_KEEP; do
  [ -n "${!c}" ] || { echo "[ERROR] sample sheet lacks a column needed for $c" >&2; exit 1; }
done

for TP in 6h 24h; do
  echo
  echo "[INFO] ---- $TP ----"
  [ "$TP" = 6h ] && echo "[INFO] 6 h command RECONSTRUCTED from the 24 h one (no 6 h command survives)."

  TP_OUT="$MIRGE_OUTPUT/$TP"
  mkdir -p "$TP_OUT"

  # kept libraries only (include_final_analysis = yes)
  mapfile -t ROWS < <(awk -F'\t' -v t="$TP" -v ci="$C_ID" -v ct="$C_TIME" -v cr="$C_TRT" -v cf="$C_FQ" -v ck="$C_KEEP" \
    'NR>1 && $ct==t && tolower($ck)=="yes" {print $ci "\t" $cr "\t" $cf}' "$SMALLRNA_SAMPLE_SHEET")
  n_ctrl=0; n_ne=0
  for r in "${ROWS[@]}"; do
    case "$(cut -f2 <<< "$r")" in Control) n_ctrl=$((n_ctrl+1)) ;; NE) n_ne=$((n_ne+1)) ;; esac
  done
  [ "$n_ctrl" = 3 ] && [ "$n_ne" = 3 ] && [ "${#ROWS[@]}" = 6 ] || {
    echo "[ERROR] expected 3 Control + 3 NE kept $TP libraries in the sample sheet; found ${#ROWS[@]} ($n_ctrl Control, $n_ne NE)" >&2; exit 1; }

  # check every FASTQ before running anything
  FILES=()
  for r in "${ROWS[@]}"; do
    IFS=$'\t' read -r sid trt fq <<< "$r"
    FILES+=("$SMALLRNA_FASTQ_DIR/$fq")
  done
  require_files "${FILES[@]}"
  for r in "${ROWS[@]}"; do
    IFS=$'\t' read -r sid trt fq <<< "$r"; echo "[INFO]   $sid  $trt  $fq"
  done
  SAMPLE_LIST="$(IFS=,; echo "${FILES[*]}")"

  CMD=(miRge3.0 -s "$SAMPLE_LIST" -lib "$MIRGE_LIB" -on "$MIRGE_ORGANISM" -db "$MIRGE_DB"
       -o "$TP_OUT" -a "$ADAPTER_3" -g "$ADAPTER_G" -cpu "$THREADS" -mEC)
  if [ "$MIRGE_DEX" = 1 ]; then
    META="$TP_OUT/DESmetadata_${TP}.csv"
    { echo "sample,group"
      for r in "${ROWS[@]}"; do IFS=$'\t' read -r sid trt fq <<< "$r"; echo "$sid,$trt"; done
    } > "$META"
    CMD+=(-dex -mdt "$META")
  fi

  echo "[INFO] command: ${CMD[*]}"
  "${CMD[@]}"

  # miRge3.0 writes into a fresh miRge.<timestamp>/ directory on every run
  RUN_DIR="$(ls -1dt "$TP_OUT"/miRge.*/ 2>/dev/null | head -n1)"
  COUNTS="${RUN_DIR%/}/miR.Counts.csv"
  [ -n "$RUN_DIR" ] && [ -f "$COUNTS" ] || { echo "[ERROR] miR.Counts.csv not found under $TP_OUT/miRge.*/" >&2; exit 1; }
  cp "$COUNTS" "$MIRGE_OUTPUT/miR.Counts_${TP}_3v3.csv"
  echo "[INFO] $TP counts: $MIRGE_OUTPUT/miR.Counts_${TP}_3v3.csv  (from $RUN_DIR)"
done

echo
echo "[INFO] miRge3.0 stage 11 complete. R03 reads miR.Counts_6h_3v3.csv and"
echo "[INFO] miR.Counts_24h_3v3.csv."
