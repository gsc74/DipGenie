#!/usr/bin/env python3
import json,subprocess,os
from pathlib import Path
C=Path(os.environ['COSIGT_WORK'])
subprocess.run(['snakemake','--snakefile','workflow/Snakefile','--cores','64','--resources','mem_mb=450000','--rerun-triggers','mtime','--rerun-incomplete','--printshellcmds','graph','--config','target=graph'],cwd=C/'workflow-graph',check=True)
targets=[]
for r in json.loads((C/'references/regions.json').read_text()):
 region=f"MHC_{r['start']}_{r['end']}"
 targets.append(str(C/f'shared/bedtools/alignment_bed/MHC/{region}/{region}.bed.gz'))
 targets.append(str(C/f'shared/kfilt/index/MHC/{region}/{region}.kfilt.idx'))
 for ext in ['.bwt.2bit.64','.pac','.ann','.amb','.0123']:
  targets.append(str(C/f'shared/bwa-mem2/index/MHC/{region}/{region}.fasta.gz')+ext)
subprocess.run(['snakemake','--snakefile','workflow/Snakefile','--cores','64','--resources','mem_mb=450000','--rerun-triggers','mtime','--notemp','--printshellcmds','--config','target=graph','--',*targets],cwd=C/'workflow-graph',check=True)
summary=[]
for r in json.loads((C/'references/regions.json').read_text()):
 region=f"MHC_{r['start']}_{r['end']}"
 f=C/f'shared/bedtools/getfasta/MHC/{region}/{region}.fasta.gz.fai'
 rows=[x.split('\t') for x in f.read_text().splitlines()];ids=[x[0] for x in rows]
 assert len(ids)==len(set(ids)) and 2<=len(ids)<=109,(r['gene'],len(ids))
 assert sum(x.startswith('CHM13#0#') for x in ids)==1
 assert not any(x.split('#')[0]=='HG002' for x in ids)
 mask=C/f'shared/odgi/paths/MHC/{region}/{region}.mask.tsv'
 assert any(x.strip()=='1' for x in mask.read_text().splitlines()),r['gene']
 summary.append({'gene':r['gene'],'candidate_haplotypes':len(ids),'reference_copies':1,'minimum_length':min(int(x[1]) for x in rows),'maximum_length':max(int(x[1]) for x in rows)})
(C/'provenance/panel-counts.json').write_text(json.dumps(summary,indent=2)+'\n')
