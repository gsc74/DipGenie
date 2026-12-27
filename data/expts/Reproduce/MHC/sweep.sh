#!/usr/bin/env bash
# Recombination budget (through Ne) and linkage weight (lambda) sweeps for DipGenie v2.1 on the MHC.
# Each setting gets its own work directory that shares all inputs with $WORK; only runs/ and
# PREFLIGHT.json differ. R is recomputed from Ne (rate 0.46 cM/Mb, 101 retained paths) and checked
# by preflight.py.
# Usage: CONFIG=/abs/config.sh bash sweep.sh <tag> <Ne> <lambda> <depth>...
#   Ne sweep:     bash sweep.sh Ne622 622 1 2x Total     (also 2500, 5000, 7500)
#   lambda sweep: bash sweep.sh lam0 9809 0 2x Total     (also 1/2 and 3/2)
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mhc=$here
tag=${1:?};ne=${2:?};lambda=${3:?};shift 3
set -a; source "${CONFIG:?}"; set +a
r=$("$PYTHON" -c "import math,sys;L=4920303;H=int(sys.argv[2]);Ne=float(sys.argv[1]);e=(L-1)*(H-1)/H*(-math.expm1(-4*Ne*4.6e-9/H));print(2*math.floor(e+0.5))" "$ne" "${TOP_H:-101}")
sweep=${WORK%/}-sweeps/$tag
mkdir -p "$sweep"
for d in data download evaluation-cache graphs panel reads reference software stratifications truth; do
  ln -sfn "$WORK/$d" "$sweep/$d"
done
sed "s#^WORK=.*#WORK=$sweep#; s#^R_V2=.*#R_V2=$r#; s#^NE=.*#NE=$ne#" "$CONFIG" > "$sweep/config.sh"
echo "DIPGENIE_LAMBDA=$lambda" >> "$sweep/config.sh"
export CONFIG=$sweep/config.sh
bash "$mhc/preflight.sh"
for depth in "$@"; do
  for mode in SR mixed; do
    bash "$mhc/04_dipgenie/run.sh" DipGenie-v2 "$mode" "$depth"
    bash "$mhc/06_evaluation/rephase.sh" "$mode" "$depth" DipGenie-v2
  done
done
echo "$tag: Ne=$ne R=$r lambda=$lambda -> $sweep/runs"
