#!/usr/bin/env python3
import gzip,json,re,shutil,subprocess
from pathlib import Path
import os
C=Path(os.environ['COSIGT_WORK'])
OLD=Path(os.environ['MHC_WORK'])
G=['HLA-A','HLA-B','HLA-C','HLA-DRB1','HLA-DQA1','HLA-DQB1']
refs=C/'references';refs.mkdir(exist_ok=True)
# Target intervals depend only on CHM13 annotation, never HG002 truth.
regions=[]
for line in gzip.open(C/'reference-annotation/annotation.gtf.gz','rt'):
 if line.startswith('#'):continue
 f=line.rstrip().split('\t')
 if f[2]!='gene':continue
 gene=re.search(r'gene_name "([^"]+)"',f[8]).group(1)
 if gene in G:
  regions.append({'gene':gene,'chrom':f[0],'start':int(f[3])-1-5000,'end':int(f[4])+5000,'gene_start':int(f[3])-1,'gene_end':int(f[4])})
assert sorted(x['gene'] for x in regions)==sorted(G)
regions.sort(key=lambda x:x['start'])
(refs/'regions.bed').write_text(''.join(f"{r['chrom']}\t{r['start']}\t{r['end']}\t{r['gene']}\t.\t2\n" for r in regions))
(refs/'regions.json').write_text(json.dumps(regions,indent=2)+'\n')
# COSIGT adds CHM13 separately. Exclude its original copy to avoid duplication.
ids=[line.split('\t')[0] for line in (OLD/'panel/panel.109.fa.fai').read_text().splitlines()]
assert len(ids)==109 and ids.count('CHM13#0#MHC')==1
ids.remove('CHM13#0#MHC');assert not any(s.split('#')[0]=='HG002' for s in ids)
(refs/'assembly-ids.txt').write_text('\n'.join(ids)+'\n')
with (refs/'panel.108.fa').open('w') as out:
 subprocess.run(['samtools','faidx','-r',str(refs/'assembly-ids.txt'),str(OLD/'panel/panel.109.fa')],stdout=out,check=True)
subprocess.run(['samtools','faidx',str(refs/'panel.108.fa')],check=True)
(refs/'assemblies.tsv').write_text(f'chromosome\tfasta\nMHC\t{refs}/panel.108.fa\n')
# Run an unmodified copy of the pinned upstream workflow in a fresh directory.
w=C/'workflow-graph';w.mkdir(exist_ok=True)
(w/'workflow').symlink_to(C/'software/cosigt/cosigt_smk/workflow',target_is_directory=True)
(w/'config').mkdir(exist_ok=True)
config={'output':str(C/'shared'),'reference':str(OLD/'panel/reference.fa'),'samples':str(refs/'samples.tsv'),'regions':str(refs/'regions.bed'),'allele_source':'assemblies','assemblies':str(refs/'assemblies.tsv'),'read_mode':'short','pansn_prefix':'CHM13#0#','tmpdir':str(C/'tmp'),'wally_viz':False,'svbyeye_viz':False,'odgi_viz':False,'pangene_viz':False,'sv_calling':False,'vcf':False}
# JSON is valid YAML; retaining all unspecified upstream defaults.
(w/'config/config.yaml').write_text(json.dumps(config,indent=2)+'\n')
(refs/'samples.tsv').write_text('sample\talignment\n')
(C/'provenance/protocol.json').write_text(json.dumps({'tool':'COSIGT 0.2','workflow_commit':'4b345e6c17c46665913e26c74069e03b76890ba1','genes':G,'region_definition':'CHM13 Immuannot gene intervals plus 5000 bp flanks on either side','reference_panel':'108 non-HG002 MHC haplotypes plus CHM13, supplied separately to avoid duplication','read_inputs':'existing Illumina MHC subsets only; no Hi-C','depths':['2x','4x','8x','16x','32x','Total'],'evaluation':'existing six-gene HG002 Q100 evaluator and Immuannot IPD-IMGT/HLA 3.55.0; parameters fixed before looking at HG002 outcomes','threads':64,'graphs':'native COSIGT locus graph construction with defaults','resource_accounting':'per-sample read alignment, COSIGT genotyping and Immuannot; shared reference construction reported separately'},indent=2)+'\n')
print(json.dumps(regions,indent=2))
