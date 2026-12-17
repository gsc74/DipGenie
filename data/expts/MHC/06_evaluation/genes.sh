#!/usr/bin/env bash
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"

: "${IMMUANNOT:=$WORK/software/Immuannot}"
: "${IMMUANNOT_REFERENCE:=$IMMUANNOT/Data-2024Feb02}"
: "${GENE_THREADS:=3}"
revision=31362c370123f6706a04ffdda6a3bf0c108328e0
if [[ ! -d "$IMMUANNOT/.git" ]]; then
  git clone https://github.com/YingZhou001/Immuannot.git "$IMMUANNOT"
  git -C "$IMMUANNOT" checkout --detach "$revision"
fi
[[ $(git -C "$IMMUANNOT" rev-parse HEAD) == "$revision" ]]

"$PYTHON" - "$IMMUANNOT" "$IMMUANNOT_REFERENCE" <<'PY'
import hashlib
from pathlib import Path
import sys
import tarfile
import urllib.request

checkout, references = map(Path, sys.argv[1:])
archive = checkout/'Data-2024Feb02.tar.gz'
if not archive.exists():
    urllib.request.urlretrieve('https://zenodo.org/api/records/10948964/files/Data-2024Feb02.tar.gz/content', archive)
assert hashlib.md5(archive.read_bytes()).hexdigest() == 'e63f75f08852176d5a78f6c4423f01bc'
if not references.exists():
    assert references == checkout/'Data-2024Feb02'
    with tarfile.open(archive) as source:
        source.extractall(checkout, filter='data')
PY

"$PYTHON" "$here/collect.py"
args=(--work "$WORK" --input "$WORK/results/benchmark.json"
      --output-dir "$WORK/gene-evaluation"
      --truth-maternal "$Q100_MATERNAL" --truth-paternal "$Q100_PATERNAL"
      --immuannot "$IMMUANNOT" --refdir "$IMMUANNOT_REFERENCE"
      --minimap2 "$(command -v "$MINIMAP2")" --threads "$GENE_THREADS")
"$PYTHON" "$here/genes.py" prepare "${args[@]}"
"$PYTHON" "$here/genes.py" annotate "${args[@]}"
"$PYTHON" "$here/genes.py" score "${args[@]}"
cp "$WORK/gene-evaluation/genes.json" "$WORK/results/genes.json"
cp "$WORK/gene-evaluation/gene-audit.json.gz" "$WORK/results/gene-audit.json.gz"
