#!/usr/bin/env bash
# hap.py SNP error classes (TP, FN, FP; FN/FP by match type) for every DipGenie v2.1 and VG run.
# Usage: snp_errors.sh [mixed|SR]   -> $WORK/snp-errors/<mode>.tsv
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"
mode=${1:-mixed}
runs=()
for depth in 2x 4x 8x 16x 32x Total; do runs+=("$WORK/runs/$mode/$depth/VG" "$WORK/runs/$mode/$depth/DipGenie-v2"); done
mkdir -p "$WORK/snp-errors"
"$PYTHON" "$here/snp_errors.py" --bcftools "$BCFTOOLS" --jobs 12 "${runs[@]}" > "$WORK/snp-errors/$mode.tsv"
cat "$WORK/snp-errors/$mode.tsv"
