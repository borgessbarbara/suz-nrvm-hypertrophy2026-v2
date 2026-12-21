#!/usr/bin/env bash
# Stage 10 - transcript quantification (Salmon 2.14.0, pinned in
# envs/environment_qc_align.yml).
#
# Builds a decoy-aware gentrome index (transcripts concatenated with the
# genome, plus a decoy list naming the genome sequences) and quantifies each
# kept sample (LONGRNA_KEEP_IDS: include_final_analysis = yes in
# metadata/longRNA_samples.tsv) with -l A --validateMappings. The four excluded
# libraries are never quantified. Every library is paired-end.
#
# Inputs (fixed paths; a missing file stops the stage):
#   $FASTA_OUTPUT/merged_transcripts.fasta          stage 08
#   $TRIM_OUTPUT/<sample_id>_1_trimmed.fastq.gz     stage 02
#   $TRIM_OUTPUT/<sample_id>_2_trimmed.fastq.gz     stage 02
#   $GENOME_FASTA                                   stage 00 (decoys)
#
# Outputs:
#   $SALMON_OUTPUT/salmon_index/                    the index
#   $SALMON_OUTPUT/salmon_index.fingerprint         what the index was built from
#   $SALMON_OUTPUT/<sample_id>/quant.sf             one folder per kept sample
#
# The index is rebuilt whenever the fingerprint (sha256 of the transcriptome
# FASTA plus the decoy mode) differs from the one stored beside it.
#
# BUILD_DECOY=0 builds a transcriptome-only index instead and warns; that does
# not match the manuscript Methods.
#
# Env: RESULTS_DIR, FASTA_OUTPUT, TRIM_OUTPUT, SALMON_OUTPUT, GENOME_FASTA,
#      THREADS, BUILD_DECOY
#
# Next: Rscript scripts/R/02_deseq2_mRNA_lncRNA.R; 11_mirge3_run.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/_activate_env.sh" env_qc_align
source "$SCRIPT_DIR/_samples.sh"
source "$SCRIPT_DIR/_references.sh"

FASTA_OUTPUT="${FASTA_OUTPUT:-${RESULTS_DIR:-results}/08_gffread_fasta}"
TRIM_OUTPUT="${TRIM_OUTPUT:-${RESULTS_DIR:-results}/02_trimmed_fastq}"
SALMON_OUTPUT="${SALMON_OUTPUT:-${RESULTS_DIR:-results}/10_salmon_quant}"
THREADS="${THREADS:-8}"
BUILD_DECOY="${BUILD_DECOY:-1}"

TRANSCRIPTOME_FASTA="$FASTA_OUTPUT/merged_transcripts.fasta"
SALMON_INDEX="$SALMON_OUTPUT/salmon_index"
INDEX_FINGERPRINT="$SALMON_OUTPUT/salmon_index.fingerprint"

# --- inputs: check everything before doing any work --------------------------
require_keep_ids
need=("$TRANSCRIPTOME_FASTA")
for id in "${LONGRNA_KEEP_IDS[@]}"; do
  need+=("$TRIM_OUTPUT/${id}_1_trimmed.fastq.gz" "$TRIM_OUTPUT/${id}_2_trimmed.fastq.gz")
done
if [ "$BUILD_DECOY" = "1" ]; then
  if [ ! -f "$GENOME_FASTA" ]; then
    echo "[ERROR] Genome FASTA not found: $GENOME_FASTA" >&2
    echo "[ERROR] A decoy-aware index needs the genome. Run stage 00, pass" >&2
    echo "[ERROR] GENOME_FASTA=..., or set BUILD_DECOY=0 to build a" >&2
    echo "[ERROR] transcriptome-only index (NOT what the Methods describe)." >&2
    exit 1
  fi
fi
require_files "${need[@]}"

mkdir -p "$SALMON_OUTPUT"

echo "[INFO] Stage 10: Salmon index and quantification"
echo "[INFO]   salmon        : $(salmon --version 2>&1 | head -1)"
echo "[INFO]   transcriptome : $TRANSCRIPTOME_FASTA"
echo "[INFO]   trimmed reads : $TRIM_OUTPUT"
echo "[INFO]   output        : $SALMON_OUTPUT"
echo "[INFO]   samples       : ${#LONGRNA_KEEP_IDS[@]} of ${#LONGRNA_IDS[@]} (include_final_analysis = yes): ${LONGRNA_KEEP_IDS[*]}"
echo "[INFO]   threads       : $THREADS"

# --- index: rebuild when the transcriptome or the decoy mode changed ---------
want_fp="transcriptome_sha256=$(sha256sum "$TRANSCRIPTOME_FASTA" | cut -d ' ' -f1)
build_decoy=$BUILD_DECOY"
have_fp=""
[ -f "$INDEX_FINGERPRINT" ] && have_fp="$(cat "$INDEX_FINGERPRINT")"

if [ -d "$SALMON_INDEX" ] && [ "$have_fp" = "$want_fp" ]; then
  echo "[INFO] Salmon index matches the current transcriptome and decoy mode; reusing it"
else
  if [ -d "$SALMON_INDEX" ]; then
    echo "[INFO] Salmon index is stale or has no fingerprint; rebuilding"
    rm -rf "$SALMON_INDEX"
  fi
  rm -f "$INDEX_FINGERPRINT"

  if [ "$BUILD_DECOY" = "1" ]; then
    echo "[INFO] Building decoy-aware (gentrome) Salmon index..."
    DECOY_DIR="$SALMON_OUTPUT/decoy"
    mkdir -p "$DECOY_DIR"

    # decoy names = every sequence identifier in the genome FASTA
    grep '^>' "$GENOME_FASTA" | cut -d ' ' -f1 | sed 's/^>//' > "$DECOY_DIR/decoys.txt"
    echo "[INFO]   decoy sequences: $(wc -l < "$DECOY_DIR/decoys.txt")"

    # gentrome = transcripts first, then genome
    cat "$TRANSCRIPTOME_FASTA" "$GENOME_FASTA" > "$DECOY_DIR/gentrome.fa"

    salmon index \
      -t "$DECOY_DIR/gentrome.fa" \
      --decoys "$DECOY_DIR/decoys.txt" \
      -i "$SALMON_INDEX" \
      -p "$THREADS" \
      -k 31

    # the gentrome is large and fully regenerable
    rm -f "$DECOY_DIR/gentrome.fa"
  else
    echo "[WARN] BUILD_DECOY=0: building a transcriptome-only index."
    echo "[WARN] This does NOT match the manuscript Methods."
    salmon index \
      -t "$TRANSCRIPTOME_FASTA" \
      -i "$SALMON_INDEX" \
      -p "$THREADS" \
      -k 31
  fi

  # written only after a successful build, so an interrupted build is redone
  printf '%s\n' "$want_fp" > "$INDEX_FINGERPRINT"
  echo "[INFO] Salmon index built: $SALMON_INDEX"
fi

# --- quantification: kept samples only, paired-end ---------------------------
for id in "${LONGRNA_KEEP_IDS[@]}"; do
  echo "[INFO] Quantifying $id"
  salmon quant \
    -i "$SALMON_INDEX" \
    -l A \
    -1 "$TRIM_OUTPUT/${id}_1_trimmed.fastq.gz" \
    -2 "$TRIM_OUTPUT/${id}_2_trimmed.fastq.gz" \
    -p "$THREADS" \
    --validateMappings \
    -o "$SALMON_OUTPUT/$id"
done

echo "[INFO] Stage 10 complete: ${#LONGRNA_KEEP_IDS[@]} samples in $SALMON_OUTPUT/<sample_id>/quant.sf"
