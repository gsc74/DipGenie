#!/usr/bin/env bash
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"
# Arguments: VG|PanGenie SR|mixed 2x|4x|8x|16x|32x|Total
exec "$PYTHON" "$here/../lib/experiment.py" "$@"
