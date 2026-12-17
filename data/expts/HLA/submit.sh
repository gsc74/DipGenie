#!/usr/bin/env bash
# Run on the existing EMR Slurm cluster after setup and input checks.
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/common.sh"
mkdir -p "$HLA_WORK/logs"
sbatch --job-name=download_qwen --partition=emr --nodes=1 --ntasks=1 \
 --cpus-per-task=64 --hint=nomultithread --exclusive --mem=0 \
 --array=0-35%8 --output="$HLA_WORK/logs/hla-%A-%a.log" \
 "$here/task.sh"
