#!/usr/bin/env bash
# Stage 07 - annotate the reconstructed transcriptome (gffcompare).
#
# Compares the merged StringTie GTF against the reference annotation, assigning
# a class code to every transcript. Produces merged.annotated.gtf (read by
# stages 08, 09, 09d and 09e) and merged.tmap / merged.refmap (the tmap is
# read by R01).
#
# gffcompare names the tmap after its input (<prefix>.<input name>.tmap) and,
# depending on the version, writes it beside the input rather than beside the
# prefix. This stage moves both maps to fixed names in GFFCOMPARE_OUTPUT.
#
# Usage:  bash scripts/bash/07_gffcompare.sh
# Env:    STRINGTIE_MERGED, GTF_FILE, GFFCOMPARE_OUTPUT, ENSEMBL_RELEASE
#
# Next: 08_gffread_extract_fasta.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/_activate_env.sh" env_qc_align
source "$SCRIPT_DIR/_references.sh"
source "$SCRIPT_DIR/_samples.sh"

STRINGTIE_MERGED="${STRINGTIE_MERGED:-${RESULTS_DIR:-results}/06_stringtie_assembly/merged.gtf}"
GFFCOMPARE_OUTPUT="${GFFCOMPARE_OUTPUT:-${RESULTS_DIR:-results}/07_gffcompare}"

require_files "$GTF_FILE" "$STRINGTIE_MERGED"

mkdir -p "$GFFCOMPARE_OUTPUT"
echo "[INFO] Stage 07: gffcompare"
echo "[INFO]   reference GTF : $GTF_FILE"
echo "[INFO]   input         : $STRINGTIE_MERGED"
echo "[INFO]   output        : $GFFCOMPARE_OUTPUT"

# Remove maps from an earlier run so a stale file cannot be picked up below.
MERGED_BASE="$(basename "$STRINGTIE_MERGED")"
for ext in tmap refmap; do
  rm -f "$GFFCOMPARE_OUTPUT/merged.$ext" \
        "$GFFCOMPARE_OUTPUT/merged.$MERGED_BASE.$ext" \
        "$(dirname "$STRINGTIE_MERGED")/merged.$MERGED_BASE.$ext"
done

gffcompare \
  -r "$GTF_FILE" \
  -o "$GFFCOMPARE_OUTPUT/merged" \
  "$STRINGTIE_MERGED"

# Move <prefix>.<input name>.{tmap,refmap} to merged.{tmap,refmap}.
for ext in tmap refmap; do
  found=""
  for cand in "$GFFCOMPARE_OUTPUT/merged.$MERGED_BASE.$ext" \
              "$(dirname "$STRINGTIE_MERGED")/merged.$MERGED_BASE.$ext"; do
    if [ -f "$cand" ]; then found="$cand"; break; fi
  done
  [ -n "$found" ] || { echo "[ERROR] gffcompare wrote no .$ext for $MERGED_BASE" >&2; exit 1; }
  mv "$found" "$GFFCOMPARE_OUTPUT/merged.$ext"
done

ANNOTATED_GTF="$GFFCOMPARE_OUTPUT/merged.annotated.gtf"
require_files "$ANNOTATED_GTF" "$GFFCOMPARE_OUTPUT/merged.tmap"

NOVEL_COUNT=$(awk -F'\t' '$3=="transcript" && /class_code "u"/' "$ANNOTATED_GTF" | wc -l)
echo "[INFO] novel intergenic transcripts (class u): $NOVEL_COUNT"
echo "[INFO] Stage 07 complete."
echo "[INFO]   $ANNOTATED_GTF"
echo "[INFO]   $GFFCOMPARE_OUTPUT/merged.tmap"
