#!/usr/bin/env bash
# Helper script to activate conda environments non-interactively
# Source this in any script that needs a specific conda environment
# Usage: source scripts/bash/_activate_env.sh env_qc_align
#
# This centralizes conda activation logic so it's not copy-pasted in every numbered script.

if [ -z "$1" ]; then
  echo "Error: _activate_env.sh requires an environment name as argument" >&2
  exit 1
fi

ENV_NAME="$1"

# Initialize conda shell hooks non-interactively
CONDA_BASE="$(conda info --base 2>/dev/null)" || {
  echo "Error: conda is not on PATH. Run the pipeline inside the Docker image (see README)." >&2
  exit 1
}

# Source the conda shell hook (works in bash/sh/zsh/etc.)
if [ -f "$CONDA_BASE/etc/profile.d/conda.sh" ]; then
  source "$CONDA_BASE/etc/profile.d/conda.sh"
else
  echo "Error: conda shell hook not found at $CONDA_BASE/etc/profile.d/conda.sh" >&2
  exit 1
fi

# Activate the requested environment. Some packages' activation scripts read
# variables that are not set (the conda compiler packages in env_feelnc read
# ADDR2LINE and others), which aborts a caller running under `set -u`. Switch
# nounset off for the activation only, then restore the caller's setting.
case $- in *u*) _suz_had_nounset=1 ;; *) _suz_had_nounset=0 ;; esac
set +u
conda activate "$ENV_NAME" 2>/dev/null || {
  echo "Error: Failed to activate conda environment '$ENV_NAME'" >&2
  echo "       The environments exist only in the Docker image; run the" >&2
  echo "       pipeline inside it (see README, Install)." >&2
  exit 1
}
[ "$_suz_had_nounset" = 1 ] && set -u
unset _suz_had_nounset

echo "[INFO] Activated conda environment: $ENV_NAME" >&2
