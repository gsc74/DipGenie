#!/usr/bin/env bash
# Install exact Linux package builds recorded for the evaluated tools.
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/common.sh"
mkdir -p "$HLA_WORK/pins" "$HLA_SOFTWARE"
"$PYTHON" - "$here/hla_data.zip" "$HLA_WORK/pins" <<'PY'
import sys,zipfile
from pathlib import Path
with zipfile.ZipFile(sys.argv[1]) as z:
 for tool in ['spechla','freebayes','fufihla']:
  Path(sys.argv[2],tool+'.txt').write_bytes(z.read('environments/'+tool+'.txt'))
PY
for tool in spechla freebayes fufihla; do
 if [[ ! -d "$HLA_ENVS/$tool/conda-meta" ]]; then
  "${MAMBA:-mamba}" create -y -p "$HLA_ENVS/$tool" --file "$HLA_WORK/pins/$tool.txt"
 fi
done
if [[ ! -d "$HLA_SOFTWARE/T1K/.git" ]]; then git clone https://github.com/mourisl/T1K.git "$HLA_SOFTWARE/T1K"; fi
git -C "$HLA_SOFTWARE/T1K" checkout --detach 9f09f4dccee4e7501b98a4e822943c0fb26a4e25
make -C "$HLA_SOFTWARE/T1K" -j "${THREADS:-64}"
# FreeBayes 1.3.2 has a separate environment; keep SpecHLA's Python environment.
mkdir -p "$HLA_SOFTWARE/spechla-dependency-bin"
ln -sfn "$HLA_ENVS/freebayes/bin/freebayes" "$HLA_SOFTWARE/spechla-dependency-bin/freebayes"
echo 'Tools installed. Immuannot and its reference are reused from the MHC study.'
