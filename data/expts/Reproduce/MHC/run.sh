#!/usr/bin/env bash
# DipGenie v2.1 and VG + HapCUT2 at one depth, short reads only (SR) and with Hi-C (mixed):
# inference, variant calling, evaluation and truth-guided rephasing.
# Usage: CONFIG=/abs/config.sh bash run.sh 2x|4x|8x|16x|32x|Total
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
depth=${1:?usage: run.sh <depth>}
for mode in SR mixed; do
  bash "$here/04_dipgenie/run.sh" DipGenie-v2 "$mode" "$depth"
  bash "$here/05_baselines/run.sh" VG "$mode" "$depth"
  for method in DipGenie-v2 VG; do bash "$here/06_evaluation/rephase.sh" "$mode" "$depth" "$method"; done
done
