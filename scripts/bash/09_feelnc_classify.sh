#!/usr/bin/env bash
# Stage 09 - lncRNA identification and classification (FEELnc).
#
#   FEELnc_filter.pl     -> candidate transcript set (exon lines only)
#   FEELnc_codpot.pl     -> .lncRNA.gtf / .mRNA.gtf / .noORF.gtf
#   FEELnc_classifier.pl -> lncRNA_classes_<prefix>_1kb_100kb.txt
#
# Settings: filter  -b transcript_biotype=protein_coding --monoex=1
#                   (as recorded for the GRCr8 run, bash_scripts.txt:293)
#           codpot  -b transcript_biotype=protein_coding -b transcript_status=KNOWN
#                   --mode=intergenic
#           classifier --window=1000 --maxwindow=100000
# Ensembl GTFs carry no transcript_status attribute, and FEELnc filters only on
# attributes a line has (lib/Parser.pm, parseAttributes), so the codpot
# transcript_status filter has no effect; it is kept as recorded.
#
# Env: GTF_FILE, GENOME_FASTA, GFFCOMPARE_OUTPUT, FEELNC_OUTPUT, PREFIX,
#      FEELNC_WINDOW, FEELNC_MAXWINDOW
#
# Next: 09b_feelnc_split_exon_gtfs.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
source "$SCRIPT_DIR/_activate_env.sh" env_qc_align

source "$SCRIPT_DIR/_references.sh"
source "$SCRIPT_DIR/_samples.sh"
GFFCOMPARE_OUTPUT="${GFFCOMPARE_OUTPUT:-${RESULTS_DIR:-results}/07_gffcompare}"
FEELNC_OUTPUT="${FEELNC_OUTPUT:-${RESULTS_DIR:-results}/09_feelnc_classify}"
FEELNC_WINDOW="${FEELNC_WINDOW:-1000}"
FEELNC_MAXWINDOW="${FEELNC_MAXWINDOW:-100000}"
# Dataset prefix. The historical analysis used CNE_6_24_HISAT2 (6 h + 24 h,
# HISAT2). Only the HISAT2 branch is carried forward; see docs/OPEN_ISSUES.md.
PREFIX="${PREFIX:-CNE_6_24_HISAT2}"

MERGED_GTF="$GFFCOMPARE_OUTPUT/merged.annotated.gtf"
require_files "$GTF_FILE" "$GENOME_FASTA" "$MERGED_GTF"

mkdir -p "$FEELNC_OUTPUT"

echo "[INFO] FEELnc stage 09"
echo "[INFO]   reference GTF : $GTF_FILE"
echo "[INFO]   genome FASTA  : $GENOME_FASTA"
echo "[INFO]   merged GTF    : $GFFCOMPARE_OUTPUT/merged.annotated.gtf"
echo "[INFO]   output        : $FEELNC_OUTPUT"
echo "[INFO]   prefix        : $PREFIX"
echo "[INFO]   window        : $FEELNC_WINDOW / $FEELNC_MAXWINDOW"

# --- Step 1: filter ---------------------------------------------------------
# FEELnc_filter emits exon lines only, with a minimal attribute set
# (gene_id / transcript_id / exon_number). That is exactly the format of the
# historical exons/*.gtf files.
CANDIDATES="$FEELNC_OUTPUT/${PREFIX}.annotated.gtf"
echo "[INFO] Step 1/3  FEELnc_filter.pl"
FEELnc_filter.pl \
  -i "$MERGED_GTF" \
  -a "$GTF_FILE" \
  -b transcript_biotype=protein_coding \
  --monoex=1 \
  --outlog "$FEELNC_OUTPUT/feelnc_filter.log" \
  > "$CANDIDATES"
echo "[INFO]   candidates: $CANDIDATES"

# --- Step 2: coding potential ----------------------------------------------
# Produces <outname>.lncRNA.gtf, <outname>.mRNA.gtf and, where ORF detection
# is inconclusive, <outname>.noORF.gtf.
CODPOT_DIR="$FEELNC_OUTPUT/codpot"
mkdir -p "$CODPOT_DIR"
echo "[INFO] Step 2/3  FEELnc_codpot.pl"
FEELnc_codpot.pl \
  -i "$CANDIDATES" \
  -a "$GTF_FILE" \
  -g "$GENOME_FASTA" \
  -b transcript_biotype=protein_coding \
  -b transcript_status=KNOWN \
  --mode=intergenic \
  --outdir "$CODPOT_DIR" \
  --outname "$PREFIX" \
  2>&1 | tee "$FEELNC_OUTPUT/feelnc_codpot.log"

CODPOT_LNC="$CODPOT_DIR/${PREFIX}.lncRNA.gtf"
if [ ! -f "$CODPOT_LNC" ]; then
  echo "[ERROR] FEELnc_codpot did not produce $CODPOT_LNC" >&2
  echo "[ERROR] contents of $CODPOT_DIR:" >&2
  ls -la "$CODPOT_DIR" >&2
  exit 1
fi
echo "[INFO]   lncRNA calls: $CODPOT_LNC"

# --- Step 3: classifier -----------------------------------------------------
CLASSES="$FEELNC_OUTPUT/lncRNA_classes_${PREFIX}_1kb_100kb.txt"
echo "[INFO] Step 3/3  FEELnc_classifier.pl"
FEELnc_classifier.pl \
  -i "$CODPOT_LNC" \
  -a "$GTF_FILE" \
  --window="$FEELNC_WINDOW" \
  --maxwindow="$FEELNC_MAXWINDOW" \
  > "$CLASSES" \
  2> "$FEELNC_OUTPUT/feelnc_classifier.log"

echo "[INFO]   classes: $CLASSES"
echo "[INFO] FEELnc stage 09 complete."
echo "[INFO] Next: scripts/bash/09b_feelnc_split_exon_gtfs.sh"
