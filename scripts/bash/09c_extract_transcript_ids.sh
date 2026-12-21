#!/usr/bin/env bash
# Stage 09c - extract unique transcript IDs from each exon GTF.
#
# Reads the three stage 09b GTFs for PREFIX (<prefix>.annotated.gtf,
# .annotated.lncRNA.gtf, .annotated.otherRNAs.gtf) and writes
# <basename>_IDs.txt beside each. Other files in the folder are ignored.
#
# Usage:  bash scripts/bash/09c_extract_transcript_ids.sh [--exons-dir DIR] [--log-dir DIR]
# Env:    EXONS_DIR, LOG_DIR, PREFIX
#
# Adapted from archive/transcriptome_metadata_original/extract_transcript_ids.sh
#
# Next: 09d_subset_merged_gtfs.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

EXONS_DIR="${EXONS_DIR:-${RESULTS_DIR:-results}/09b_exons}"
LOG_DIR="${LOG_DIR:-${RESULTS_DIR:-results}/logs}"
PREFIX="${PREFIX:-CNE_6_24_HISAT2}"

usage() {
  cat <<'EOF'
Usage: 09c_extract_transcript_ids.sh [--exons-dir DIR] [--log-dir DIR]

Reads <PREFIX>.annotated{,.lncRNA,.otherRNAs}.gtf in --exons-dir and writes
<basename>_IDs.txt beside each.

  --exons-dir DIR   default $RESULTS_DIR/09b_exons   (env EXONS_DIR)
  --log-dir   DIR   default $RESULTS_DIR/logs        (env LOG_DIR)
  env PREFIX        default CNE_6_24_HISAT2
EOF
}

while [ $# -gt 0 ]; do
  case "$1" in
    --exons-dir) EXONS_DIR="$2"; shift 2 ;;
    --log-dir)   LOG_DIR="$2";   shift 2 ;;
    --help|-h)   usage; exit 0 ;;
    *) echo "[ERROR] unknown argument: $1" >&2; usage >&2; exit 1 ;;
  esac
done

source "$SCRIPT_DIR/_activate_env.sh" env_qc_align
source "$SCRIPT_DIR/_samples.sh"

gtfs=()
for kind in annotated annotated.lncRNA annotated.otherRNAs; do
  gtfs+=("$EXONS_DIR/${PREFIX}.${kind}.gtf")
done
require_files "${gtfs[@]}"

mkdir -p "$LOG_DIR"
LOG_FILE="$LOG_DIR/transcript_extraction_$(date +%Y%m%d_%H%M%S).log"

log() { echo "$1" | tee -a "$LOG_FILE"; }

log "=== Transcript ID extraction (stage 09c) ==="
log "Started at: $(date)"
log "Exons dir : $EXONS_DIR"
log ""

for gtf_file in "${gtfs[@]}"; do
  base="$(basename "${gtf_file%.gtf}")"
  out="$EXONS_DIR/${base}_IDs.txt"
  log "Processing: $(basename "$gtf_file")"

  grep -o 'transcript_id "[^"]*"' "$gtf_file" \
    | sed 's/transcript_id "//g' \
    | sed 's/"//g' \
    | sort -u > "$out"

  count=$(wc -l < "$out")
  if [ "$count" -eq 0 ]; then
    echo "[ERROR] no transcript_id found in $gtf_file — refusing to continue with an empty ID list." >&2
    exit 1
  fi
  log "  -> $count unique transcript IDs in $(basename "$out")"
done

log ""
log "Completed at: $(date)"
echo "[INFO] stage 09c complete. Log: $LOG_FILE"
echo "[INFO] Next: scripts/bash/09d_subset_merged_gtfs.sh"
