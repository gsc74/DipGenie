#!/usr/bin/env bash
set -Eeuo pipefail
set -a
source "${HLA_CONFIG:?Set HLA_CONFIG to your edited config.example.sh copy}"
set +a
: "${HLA_WORK:?}" "${MHC_WORK:?}" "${HLA_ENVS:?}" "${HLA_SOFTWARE:?}"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=${THREADS:-64} OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONPATH LD_LIBRARY_PATH
mkdir -p "$HLA_WORK"
