#!/usr/bin/env python3
"""Per-run COSIGT working directory sharing the panel graphs and indexes built by prepare."""
import json, os, sys
from pathlib import Path
C = Path(os.environ['COSIGT_WORK']); sample, depth = sys.argv[1:3]
base = json.loads((C/'workflow-graph/config/config.yaml').read_text())
w = C/'runs'/sample/depth; w.mkdir(parents=True, exist_ok=True)
(w/'workflow').symlink_to(C/'workflow-runs', target_is_directory=True)  # cosigt_workflow.py
(w/'config').mkdir(exist_ok=True)
(w/'config/samples.tsv').write_text(f'sample\talignment\n{sample}\t{C}/alignments/{sample}/{depth}/reads.bam\n')
(w/'config/config.yaml').write_text(json.dumps(base | dict(output=str(w/'output'), samples=str(w/'config/samples.tsv'),
                                                            tmpdir=str(w/'tmp')), indent=2)+'\n')
o = w/'output'; o.mkdir(exist_ok=True)
for name in ['metadata', 'minimap2', 'impg', 'bedtools', 'pggb', 'odgi', 'cluster', 'panplexity', 'meryl']:
    (o/name).symlink_to(C/'shared'/name, target_is_directory=True)
for name in ['kfilt', 'bwa-mem2']:
    (o/name).mkdir(exist_ok=True); (o/name/'index').symlink_to(C/'shared'/name/'index', target_is_directory=True)
