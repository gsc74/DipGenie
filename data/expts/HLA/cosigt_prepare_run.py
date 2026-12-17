#!/usr/bin/env python3
import json,os,sys
from pathlib import Path
C=Path(os.environ['COSIGT_WORK'])
base=json.loads((C/'workflow-graph/config/config.yaml').read_text())
for depth in [sys.argv[1]]:
 w=C/'runs'/depth;w.mkdir(parents=True,exist_ok=True)
 (w/'workflow').symlink_to(C/'software/cosigt/cosigt_smk/workflow',target_is_directory=True)
 (w/'config').mkdir(exist_ok=True)
 (w/'config/samples.tsv').write_text(f'sample\talignment\nHG002\t{C}/alignments/{depth}/reads.bam\n')
 cfg=base|{'output':str(w/'output'),'samples':str(w/'config/samples.tsv'),'tmpdir':str(w/'tmp')}
 (w/'config/config.yaml').write_text(json.dumps(cfg,indent=2)+'\n')
 o=w/'output';o.mkdir(exist_ok=True)
 for name in ['metadata','minimap2','impg','bedtools','pggb','odgi','cluster','panplexity','meryl']:
  (o/name).symlink_to(C/'shared'/name,target_is_directory=True)
 for name in ['kfilt','bwa-mem2']:
  (o/name).mkdir(exist_ok=True);(o/name/'index').symlink_to(C/'shared'/name/'index',target_is_directory=True)
