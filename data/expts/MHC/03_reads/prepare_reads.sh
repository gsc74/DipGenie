#!/usr/bin/env bash
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"
"$PYTHON" "$here/extract.py" SR "$SR_R1" "$SR_R2"
"$PYTHON" "$here/extract.py" HiC "$HIC_R1" "$HIC_R2"
