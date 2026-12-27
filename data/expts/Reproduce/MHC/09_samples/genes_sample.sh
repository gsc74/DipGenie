#!/usr/bin/env bash
# Gene recovery for one sample against its DiGi MHC haplotypes (Zenodo 24690644, assemblies/test_samples).
# Usage: CONFIG=/abs/config.sh bash genes_sample.sh <sample>   (after run_sample.py)
set -Eeuo pipefail
S=${1:?sample}
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"
bash "$here/../06_evaluation/setup_immuannot.sh"
: "${IMMUANNOT:=$WORK/software/Immuannot}" "${IMMUANNOT_REFERENCE:=$IMMUANNOT/Data-2024Feb02}" "${GENE_THREADS:=3}"
T=$WORK/samples/truth/assemblies/test_samples
[ -s "$T/HG02055_pat.fa" ] || { mkdir -p "$WORK/samples/truth"; tar -xJf "$WORK/download/assemblies.tar.xz" -C "$WORK/samples/truth" assemblies/test_samples; }
# HG002: Q100 v1.1, as for all other HG002 results; other samples: DiGi truth haplotypes (Zenodo 24690644).
if [ "$S" == HG002 ]; then M=$Q100_MATERNAL F=$Q100_PATERNAL ID=HG002-Q100-v1.1-chr6-samples
else M=$T/${S}_mat.fa F=$T/${S}_pat.fa ID=DiGi-$S-MHC; fi
args=(--work "$WORK" --input "$WORK/samples/$S/benchmark.json" --output-dir "$WORK/samples/$S/gene-evaluation"
      --truth-maternal "$M" --truth-paternal "$F" --reference-id "$ID"
      --immuannot "$IMMUANNOT" --refdir "$IMMUANNOT_REFERENCE" --minimap2 "$(command -v "$MINIMAP2")" --threads "$GENE_THREADS")
"$PYTHON" "$here/../06_evaluation/genes.py" prepare "${args[@]}"
for i in $(seq 0 15); do "$PYTHON" "$here/../06_evaluation/genes.py" annotate "${args[@]}" --shard $i --shards 16 & done
wait
"$PYTHON" "$here/../06_evaluation/genes.py" score "${args[@]}"
echo "$S: $WORK/samples/$S/gene-evaluation/genes.json"
