#!/usr/bin/env bash
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tools=(DipGenie-v2 spechla t1k fufihla hifiasm cosigt)
depths=(2x 4x 8x 16x 32x Total)
exec bash "$here/run.sh" "${tools[$((SLURM_ARRAY_TASK_ID / 6))]}" "${depths[$((SLURM_ARRAY_TASK_ID % 6))]}"
