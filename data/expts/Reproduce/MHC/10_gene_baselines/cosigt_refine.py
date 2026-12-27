#!/usr/bin/env python3
"""COSIGT panel-only boundary refinement (impg refine) of the gene-body regions before building locus graphs."""
import json,os,shutil,subprocess
from pathlib import Path
C=Path(os.environ['COSIGT_WORK']);r=C/'references';w=C/'workflow-graph'
for ext in ['bed','json']:shutil.copy2(r/f'regions.{ext}',r/f'regions.initial.{ext}')
(r/'refine-input.bed').write_text(''.join('CHM13#0#'+'\t'.join(line.split('\t')[:4])+'\n' for line in (r/'regions.bed').read_text().splitlines()))
index=C/'shared/impg/MHC/MHC.paf.gz.impg';paf=C/'shared/minimap2/MHC/MHC.paf.gz'
subprocess.run(['snakemake','--snakefile','workflow/Snakefile','--cores','64','--resources','mem_mb=450000','--rerun-triggers','mtime','--printshellcmds',str(index),'--config','target=graph'],cwd=w,check=True)
# No blacklist is supplied. impg 0.3.3 does not accept the later --blacklist-bed
# argument used by the current workflow, so omit that empty/no-op option.
with (r/'refined.native.bed').open('w') as out:
 subprocess.run(['impg','refine','-p',str(paf),'-b',str(r/'refine-input.bed'),'-i',str(index),'-d','200000','--span-bp','1000','--pansn-mode','haplotype','--extension-step','10000','--support-output',str(r/'refined-support.bed'),'-t','4'],stdout=out,check=True)
rows=json.loads((r/'regions.json').read_text());bounds={};support={}
for line in (r/'refined.native.bed').read_text().splitlines():
 if line.startswith('#'):continue
 f=line.split('\t');support[f[3]]=int(f[5]);bounds[f[3]]=(int(f[1]),int(f[2]))
assert set(bounds)=={x['gene'] for x in rows}
for row in rows:row['start'],row['end']=bounds[row['gene']]
(r/'regions.json').write_text(json.dumps(rows,indent=2)+'\n')
(r/'regions.bed').write_text(''.join(f"MHC\t{x['start']}\t{x['end']}\t{x['gene']}\t.\t2\n" for x in rows))
# Genes absent from some haplotypes (e.g. pseudogenes) are spanned by fewer than 108 haplotypes.
(C/'provenance/refined-support.json').write_text(json.dumps(support,indent=2)+'\n')
