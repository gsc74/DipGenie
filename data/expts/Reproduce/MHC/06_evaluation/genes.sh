#!/usr/bin/env bash
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"

bash "$here/setup_immuannot.sh"
: "${IMMUANNOT:=$WORK/software/Immuannot}" "${IMMUANNOT_REFERENCE:=$IMMUANNOT/Data-2024Feb02}" "${GENE_THREADS:=3}"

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
