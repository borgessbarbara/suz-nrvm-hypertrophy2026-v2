#!/usr/bin/env bash
# Verify the conda environments inside the Docker image.
#
# The environments are built only by the Dockerfile (there is no host conda
# route). This check, run by the image's check stage and runnable inside the
# container, confirms for each environment that:
#   - envs/environment_<name>.yml declares `name: env_<name>`, which is what
#     scripts/bash/_activate_env.sh activates;
#   - env_<name> exists and activates;
#   - every binary the stages call is on PATH inside it;
#   - gawk really is GNU awk (stage 09e needs 3-argument match()).
#
# Usage:  bash scripts/checks/check_conda_envs.sh [--only NAME[,NAME]]
#         names: qc_align feelnc mirge intarna circrna (default: all five)

set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ENV_DIR="$(cd "$SCRIPT_DIR/../.." && pwd)/envs"

ALL="qc_align feelnc mirge intarna circrna"
TARGETS="$ALL"
while [ $# -gt 0 ]; do
  case "$1" in
    --only)    TARGETS="$(echo "$2" | tr ',' ' ')"; shift 2 ;;
    --help|-h) sed -n '2,15p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "[ERROR] unknown argument: $1" >&2; exit 1 ;;
  esac
done

command -v conda >/dev/null 2>&1 || {
  echo "[ERROR] conda is not on PATH. Run this inside the Docker image (see README)." >&2
  exit 1; }
# shellcheck source=/dev/null
source "$(conda info --base)/etc/profile.d/conda.sh"

# name -> the binaries that must be callable after activation
binaries_for() {
  case "$1" in
    qc_align) echo "fastqc fastp multiqc hisat2 hisat2-build samtools stringtie gffcompare gffread salmon gawk pigz" ;;
    feelnc)   echo "FEELnc_filter.pl FEELnc_codpot.pl FEELnc_classifier.pl" ;;
    mirge)    echo "miRge3.0 bowtie samtools Rscript" ;;
    intarna)  echo "IntaRNA" ;;
    circrna)  echo "hisat2 STAR bwa samtools fastp CIRCexplorer2 CIRIquant stringtie bedtools perl gawk" ;;
  esac
}

echo "== verifying the conda environments ($(conda --version)) =="
status=0
for short in $TARGETS; do
  case " $ALL " in *" $short "*) ;; *)
    echo "[ERROR] unknown environment: $short (expected one of: $ALL)" >&2
    status=1; continue ;;
  esac
  env_name="env_$short"
  yml="$ENV_DIR/environment_${short}.yml"
  echo ""
  echo "-- $env_name"

  if [ ! -f "$yml" ]; then echo "  [FAIL] missing $yml" >&2; status=1; continue; fi
  declared="$(awk '/^name:/{print $2; exit}' "$yml")"
  if [ "$declared" != "$env_name" ]; then
    echo "  [FAIL] $yml declares 'name: $declared'; the stages activate '$env_name'" >&2
    status=1; continue
  fi

  # nounset off around activation: some activation scripts read unset
  # variables (see scripts/bash/_activate_env.sh).
  set +u
  conda activate "$env_name" 2>/dev/null || {
    set -u; echo "  [FAIL] $env_name does not exist or does not activate" >&2; status=1; continue; }
  set -u

  missing=0
  for b in $(binaries_for "$short"); do
    if command -v "$b" >/dev/null 2>&1; then
      printf "  ok      %s\n" "$b"
    else
      printf "  MISSING %s\n" "$b"; missing=$((missing + 1))
    fi
  done
  [ "$missing" -gt 0 ] && { echo "  [FAIL] $missing binary/binaries missing from $env_name" >&2; status=1; }

  if [ "$short" = "qc_align" ] || [ "$short" = "circrna" ]; then
    if echo | gawk 'BEGIN{ if (match("ab","(a)(b)",m)==0) exit 1 }' 2>/dev/null; then
      echo "  ok      gawk supports 3-argument match()"
    else
      echo "  [FAIL] gawk does not support 3-argument match(); stage 09e would be wrong" >&2
      status=1
    fi
  fi

  set +u; conda deactivate; set -u
done

echo ""
if [ "$status" -eq 0 ]; then echo "PASS"; else echo "FAILED - see the errors above."; fi
exit $status
