#!/usr/bin/env bash
# Gene recovery of COSIGT and Locityper for one sample, scored as in 09_samples/genes_sample.sh, but each true
# gene is compared only with the two sequences the tool selected for that gene's locus (per_locus rows).
# Usage: score_sample.sh <sample>
set -Eeuo pipefail
S=${1:?sample}
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/common.sh"
B=$WORK/samples/$S/benchmark-baselines.json
"$PYTHON" - "$S" "$B" <<'PY'
import json, os, sys, hashlib
from pathlib import Path
S, out = sys.argv[1], Path(sys.argv[2]); W = Path(os.environ['WORK'])
digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
depths = list(json.loads((Path(os.environ['READS'])/S/'SR/COMPLETE.json').read_text())['rows'])
rows = []
for d in depths:
    for m in ('COSIGT', 'Locityper'):
        run = W/'samples'/S/'runs/SR'/d/m
        rows.append(dict(method=m, mode='SR', depth=d, status='COMPLETE', per_locus=True, sequence=dict(
            inputs={str((run/f'hap{i}.fa').relative_to(W)): digest(run/f'hap{i}.fa') for i in (1, 2)})))
out.write_text(json.dumps(dict(sample=S, depths=depths, rows=rows), indent=2)+'\n')
PY
bash "$here/../06_evaluation/setup_immuannot.sh"
T=$WORK/samples/truth/assemblies/test_samples
[ -s "$T/HG02055_pat.fa" ] || { mkdir -p "$WORK/samples/truth"; tar -xJf "$WORK/download/assemblies.tar.xz" -C "$WORK/samples/truth" assemblies/test_samples; }
# HG002: Q100 v1.1, as for all other HG002 results; other samples: DiGi truth haplotypes (Zenodo 24690644).
if [ "$S" == HG002 ]; then M=$Q100_MATERNAL F=$Q100_PATERNAL ID=HG002-Q100-v1.1-chr6-samples
else M=$T/${S}_mat.fa F=$T/${S}_pat.fa ID=DiGi-$S-MHC; fi
args=(--work "$WORK" --input "$B" --output-dir "$WORK/samples/$S/gene-evaluation-baselines"
      --truth-maternal "$M" --truth-paternal "$F" --reference-id "$ID"
      --immuannot "$IMMUANNOT" --refdir "$IMMUANNOT_REFERENCE" --minimap2 "$(command -v "$MINIMAP2")" --threads 3)
"$PYTHON" "$here/../06_evaluation/genes.py" prepare "${args[@]}"
for i in $(seq 0 15); do "$PYTHON" "$here/../06_evaluation/genes.py" annotate "${args[@]}" --shard $i --shards 16 & done
wait
"$PYTHON" "$here/../06_evaluation/genes.py" score "${args[@]}"
