#!/usr/bin/env bash
# Stage 09e - produce the lncRNA-depleted merged GTF.
#
# Removes every record belonging to a transcript in the lncRNA set
# (<PREFIX>.annotated.lncRNA_tx.gtf), giving
# filtered_merged_<PREFIX>.annotated.gtf, which R01 reads as its other-RNA input.
#
# REQUIRES GNU AWK. The filter uses the three-argument form of match(), which
# only gawk implements. Under mawk the capture group is never populated, every
# line passes, and the output is an unfiltered GTF that looks correct. The
# stage checks for gawk and aborts if it is missing.
#
# Usage:  bash scripts/bash/09e_filter_out_lncRNAs.sh [--transcripts-dir DIR]
#                [--merged-dir DIR] [--merged-gtf NAME] [--out-dir DIR]
#
# Adapted from archive/transcriptome_metadata_original/filter_out_lncRNAs.sh
#
# Next: Rscript scripts/R/01_transcriptome_metadata_annotation.R

set -euo pipefail

TRANSCRIPTS_DIR="${TRANSCRIPTS_DIR:-${RESULTS_DIR:-results}/09d_transcripts}"
MERGED_DIR="${MERGED_DIR:-${RESULTS_DIR:-results}/07_gffcompare}"
MERGED_GTF_NAME="${MERGED_GTF_NAME:-merged.annotated.gtf}"
OUT_DIR="${OUT_DIR:-}"
PREFIX="${PREFIX:-CNE_6_24_HISAT2}"

usage() {
  cat <<'EOF'
Usage: 09e_filter_out_lncRNAs.sh [options]

  --transcripts-dir DIR  stage 09d output   (default $RESULTS_DIR/09d_transcripts)
  --merged-dir DIR       gffcompare output  (default $RESULTS_DIR/07_gffcompare)
  --merged-gtf NAME      merged GTF name    (default merged.annotated.gtf)
  --out-dir DIR          default: same as --transcripts-dir
  env PREFIX             default CNE_6_24_HISAT2

Reads <PREFIX>.annotated.lncRNA_tx.gtf and writes
filtered_merged_<PREFIX>.annotated.gtf containing every record of the merged
GTF whose transcript is NOT in that lncRNA set.
EOF
}

while [ $# -gt 0 ]; do
  case "$1" in
    --transcripts-dir) TRANSCRIPTS_DIR="$2"; shift 2 ;;
    --merged-dir)      MERGED_DIR="$2";      shift 2 ;;
    --merged-gtf)      MERGED_GTF_NAME="$2"; shift 2 ;;
    --out-dir)         OUT_DIR="$2";         shift 2 ;;
    --help|-h)         usage; exit 0 ;;
    *) echo "[ERROR] unknown argument: $1" >&2; usage >&2; exit 1 ;;
  esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/_activate_env.sh" env_qc_align
source "$SCRIPT_DIR/_samples.sh"
OUT_DIR="${OUT_DIR:-$TRANSCRIPTS_DIR}"

# --- hard requirement: GNU awk with 3-argument match() ----------------------
AWK_BIN="${AWK_BIN:-}"
if [ -z "$AWK_BIN" ]; then
  for cand in gawk awk; do
    if command -v "$cand" >/dev/null 2>&1 &&
       echo 'x' | "$cand" '{ if (match($0, /(x)/, a)) exit 0; exit 1 }' >/dev/null 2>&1; then
      AWK_BIN="$cand"; break
    fi
  done
fi
if [ -z "$AWK_BIN" ]; then
  cat >&2 <<'EOF'
[ERROR] GNU awk is required by this stage.

This filter uses the three-argument form of match():
    match($0, /transcript_id "([^"]+)"/, arr)
which only GNU awk implements. Under mawk or BSD awk the capture group is
never populated, every line passes the filter, and the output is an
UNFILTERED GTF that looks correct. That would silently corrupt R01.

Install gawk (it is pinned in envs/environment_qc_align.yml) or set AWK_BIN
to a GNU awk binary.
EOF
  exit 1
fi
echo "[INFO] using GNU awk: $AWK_BIN ($("$AWK_BIN" --version 2>/dev/null | head -1))"

MERGED_GTF="$MERGED_DIR/$MERGED_GTF_NAME"
tx_file="$TRANSCRIPTS_DIR/${PREFIX}.annotated.lncRNA_tx.gtf"
require_files "$MERGED_GTF" "$tx_file"
mkdir -p "$OUT_DIR"

ident="$PREFIX"
id_list="$OUT_DIR/${ident}_transcript_ids.txt"
output_file="$OUT_DIR/filtered_merged_${ident}.annotated.gtf"

"$AWK_BIN" -F 'transcript_id "' '{ if (NF>1) { split($2,a,"\""); print a[1] } }' "$tx_file" \
  | sort -u > "$id_list"
n_ids=$(wc -l < "$id_list")
[ "$n_ids" -gt 0 ] || { echo "[ERROR] no transcript IDs extracted from $tx_file" >&2; exit 1; }

"$AWK_BIN" -v idfile="$id_list" '
  BEGIN { while ((getline id < idfile) > 0) ids[id] = 1; close(idfile) }
  {
    if (match($0, /transcript_id "([^"]+)"/, arr)) {
      if (!(arr[1] in ids)) print $0
    } else {
      print $0
    }
  }
' "$MERGED_GTF" > "$output_file"

n_in=$(wc -l < "$MERGED_GTF")
n_out=$(wc -l < "$output_file")
echo "[INFO] $ident: removed $n_ids lncRNA transcripts; $n_in -> $n_out lines"

if [ "$n_out" -ge "$n_in" ]; then
  echo "[ERROR] $output_file is not smaller than the input. The filter did nothing —" >&2
  echo "[ERROR] this is the classic symptom of a non-GNU awk. Aborting." >&2
  exit 1
fi

echo "[INFO] stage 09e complete -> $OUT_DIR"
echo "[INFO] Next: Rscript scripts/R/01_transcriptome_metadata_annotation.R"
