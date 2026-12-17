#!/usr/bin/env bash
set -Eeuo pipefail
set -a
source "${CONFIG:?Set CONFIG to your edited MHC config.example.sh copy}"
set +a
: "${REPO:?}" "${WORK:?}" "${PYTHON:?}"
export MHC_SCRIPTS="$REPO/data/expts/MHC"
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$WORK"
