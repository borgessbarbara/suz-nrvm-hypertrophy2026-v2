#!/usr/bin/env bash
# Stage 12 - lncRNA-miRNA duplex prediction (IntaRNA).
#
# Four runs, pairing UP lncRNAs against DOWN miRNAs and vice versa at each time
# point, because a sponging relationship predicts opposite directions. All use
# --mode=M --outMode=C. R21 later retains duplexes with MFE <= -20 kcal/mol.
#
# The commands, inputs and output names are the four lncRNA-miRNA lines of
# archive/final_package_v3_original/03_INTARNA_COMMANDS/IntaRNA_commands_as_used.sh
# (also IntaRNA_manifest.tsv). The output names must not change: R21 globs
# Interact_*.csv and parses the RNA type and directions out of them.
#
# Inputs (fixed paths, all checked before the first run):
#   targets  $RESULTS_DIR/R19_intarna_lncRNA_candidates/Candidates_lncRNA_{6h,24h}_{UP,DOWN}.fa
#   queries  $RESULTS_DIR/R14_mirna_mRNA_integration/miRNA_FASTA_by_condition/miRNAs_{UP,DOWN}_{6,24}hr.fa
#
# Usage:  bash scripts/bash/12_intarna_run.sh [--lnc-fasta-dir DIR]
#                [--mirna-fasta-dir DIR] [--out-dir DIR] [--threads N]
# Env:    RESULTS_DIR, INTARNA_CANDIDATES_DIR, MIRNA_FASTA_DIR,
#         INTARNA_OUTPUT, THREADS
#
# Runs in its own conda environment (env_intarna).
#
# Next: 12b_circrna_references.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

RES="${RESULTS_DIR:-results}"
INTARNA_CANDIDATES_DIR="${INTARNA_CANDIDATES_DIR:-$RES/R19_intarna_lncRNA_candidates}"
MIRNA_FASTA_DIR="${MIRNA_FASTA_DIR:-$RES/R14_mirna_mRNA_integration/miRNA_FASTA_by_condition}"
INTARNA_OUTPUT="${INTARNA_OUTPUT:-$RES/12_intarna_interactions}"
THREADS="${THREADS:-1}"

usage() {
  cat <<'EOF'
Usage: 12_intarna_run.sh [options]

  --lnc-fasta-dir DIR    lncRNA target FASTAs (default $RESULTS_DIR/R19_intarna_lncRNA_candidates)
  --mirna-fasta-dir DIR  miRNA query FASTAs   (default $RESULTS_DIR/R14_mirna_mRNA_integration/miRNA_FASTA_by_condition)
  --out-dir DIR          default $RESULTS_DIR/12_intarna_interactions
  --threads N            IntaRNA --threads (default 1; the originals did not set it)

Runs the four lncRNA-miRNA IntaRNA commands recorded in
archive/final_package_v3_original/03_INTARNA_COMMANDS/IntaRNA_commands_as_used.sh.
EOF
}

while [ $# -gt 0 ]; do
  case "$1" in
    --lnc-fasta-dir)   INTARNA_CANDIDATES_DIR="$2"; shift 2 ;;
    --mirna-fasta-dir) MIRNA_FASTA_DIR="$2";        shift 2 ;;
    --out-dir)         INTARNA_OUTPUT="$2";         shift 2 ;;
    --threads)         THREADS="$2";                shift 2 ;;
    --help|-h)         usage; exit 0 ;;
    *) echo "[ERROR] unknown argument: $1" >&2; usage >&2; exit 1 ;;
  esac
done

source "$SCRIPT_DIR/_activate_env.sh" env_intarna

# state  lnc_direction  mirna_direction
runs=(
  "6h   UP   DOWN"
  "6h   DOWN UP"
  "24h  UP   DOWN"
  "24h  DOWN UP"
)

echo "[INFO] IntaRNA stage 12 (lncRNA-miRNA)"
echo "[INFO]   lncRNA FASTAs : $INTARNA_CANDIDATES_DIR"
echo "[INFO]   miRNA FASTAs  : $MIRNA_FASTA_DIR"
echo "[INFO]   output        : $INTARNA_OUTPUT"

missing=0
for spec in "${runs[@]}"; do
  read -r state ldir mdir <<<"$spec"
  hr="${state%h}"
  target="$INTARNA_CANDIDATES_DIR/Candidates_lncRNA_${state}_${ldir}.fa"
  query="$MIRNA_FASTA_DIR/miRNAs_${mdir}_${hr}hr.fa"
  # -s: an empty FASTA (no DE lncRNA or miRNA in that set) stops the run too
  [ -s "$target" ] || { echo "[ERROR] missing or empty target FASTA: $target" >&2; missing=1; }
  [ -s "$query" ]  || { echo "[ERROR] missing or empty query FASTA : $query"  >&2; missing=1; }
done
if [ "$missing" -ne 0 ]; then
  echo "[ERROR] The lncRNA targets come from scripts/R/19_extract_lncRNA_for_intarna.R," >&2
  echo "[ERROR] the miRNA queries from scripts/R/14_mirna_mRNA_integration.R." >&2
  exit 1
fi

mkdir -p "$INTARNA_OUTPUT"

for spec in "${runs[@]}"; do
  read -r state ldir mdir <<<"$spec"
  hr="${state%h}"
  target="$INTARNA_CANDIDATES_DIR/Candidates_lncRNA_${state}_${ldir}.fa"
  query="$MIRNA_FASTA_DIR/miRNAs_${mdir}_${hr}hr.fa"
  out="$INTARNA_OUTPUT/Interact_Lnc${ldir}_mi${mdir}_${state}_modeM.csv"

  echo "[INFO] IntaRNA Lnc${ldir} x mi${mdir} @ ${state}"
  echo "[INFO]   -t $(basename "$target")  -q $(basename "$query")"
  IntaRNA --mode=M -t "$target" -q "$query" --outMode=C --out "$out" \
          ${THREADS:+--threads "$THREADS"}

  n=$(( $(wc -l < "$out") - 1 ))
  echo "[INFO]   -> $(basename "$out")  ($n duplexes)"
done

echo "[INFO] stage 12 complete -> $INTARNA_OUTPUT"
echo "[INFO] Downstream: R21 retains duplexes with MFE <= -20 kcal/mol."
