#!/usr/bin/env bash
# Immuannot annotation of the CHM13 MHC and the target loci derived from it (shared by COSIGT and Locityper).
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/common.sh"
bash "$here/../06_evaluation/setup_immuannot.sh"
A=$GB/reference-annotation; mkdir -p "$A"
[ -s "$A/annotation.gtf.gz" ] || bash "$IMMUANNOT/scripts.pub.v3/immuannot.sh" -c "$WORK/panel/reference.fa" \
  -r "$IMMUANNOT_REFERENCE" -o "$A/annotation" -t "$THREADS" > "$A/immuannot.log" 2>&1
"$PYTHON" "$here/loci.py" "$A/annotation.gtf.gz" "$GB"
