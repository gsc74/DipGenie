#!/usr/bin/env python3
"""Prepare the common coordinate reference, held-out panel and MHC truth domains."""
import gzip, os
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK, HERE, START, END, tool, run

log=WORK/'prepare.log'
dl=WORK/'download'
ref=WORK/'reference';ref.mkdir(parents=True,exist_ok=True)
if not (ref/'CHM13v2.fa').exists():
    run(['tar','-xzf',dl/'CHM13v2.tar.gz','-C',ref,'--strip-components=1'],log)
if not (ref/'CHM13v2.fa.fai').exists():run([tool('SAMTOOLS'),'faidx',ref/'CHM13v2.fa'],log)
if not (ref/'CHM13v2.sdf').exists():run([tool('RTG'),'format','-o',ref/'CHM13v2.sdf',ref/'CHM13v2.fa'],log)
with (ref/'MHC.fa').open('w') as out:
    run([tool('SAMTOOLS'),'faidx',ref/'CHM13v2.fa',f'chr6:{START+1}-{END}'],log,stdout=out)
import pysam
if not (ref/'CHM13v2.fa.gz').exists():
    pysam.tabix_compress(str(ref/'CHM13v2.fa'),str(ref/'CHM13v2.fa.gz'))
    run([tool('SAMTOOLS'),'faidx',ref/'CHM13v2.fa.gz'],log)
data=WORK/'data';data.mkdir(exist_ok=True)
for name in ('assemblies','graphs'):
    if not (data/name).exists():run(['tar','-xf',dl/(name+'.tar.xz'),'-C',data],log)
(WORK/'panel').mkdir(exist_ok=True)
run([sys.executable,HERE/'02_panel/assemble_panel.py'],log)
run([tool('SAMTOOLS'),'faidx',WORK/'panel/reference.fa'],log)
strata=WORK/'stratifications';strata.mkdir(exist_ok=True)
if not (strata/'CHM13-all-stratifications.tsv').exists():
    run(['tar','-xzf',dl/'genome-stratifications-CHM13@all.tar.gz','-C',strata,'--strip-components=1'],log)
truth=WORK/'truth';truth.mkdir(exist_ok=True)
for kind in ('smvar','stvar'):
    vcf=dl/f'HG002_CHM13v2.0_v5.0q_{kind}.vcf.gz'
    if not Path(str(vcf)+'.tbi').exists():run([tool('BCFTOOLS'),'index','-t',vcf],log)
    run([tool('BCFTOOLS'),'view','-r',f'chr6:{START+1}-{END}',vcf,
         '-Oz','-o',truth/(kind+'.vcf.gz')],log)
    run([tool('BCFTOOLS'),'index','-f','-t',truth/(kind+'.vcf.gz')],log)
    rows=[]
    for line in (dl/f'HG002_CHM13v2.0_v5.0q_{kind}.benchmark.bed').read_text().splitlines():
        if line.startswith(('#','track','browser')):continue
        contig,a,b=line.split()[:3]
        a,b=max(START,int(a)),min(END,int(b))
        if contig=='chr6' and a<b:rows.append(f'{contig}\t{a}\t{b}\n')
    assert rows
    (truth/(kind+'.bed')).write_text(''.join(rows))
