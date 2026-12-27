#!/usr/bin/env python3
"""All per-run metrics of the MHC results, as for chromosome 1, as TSV.

SNP and SV precision/recall/F1 (hap.py, Truvari refine); switch and Hamming error rates of the
haplotype sequences (yak trioeval; DipGenie FASTA, VG CHM13 consensus of the phased calls) and
phase-block N50 (Merqury); masked VCF-consensus switch and Hamming error rates before and after
truth-guided rephasing (phasing/phasing.tsv, rephase.py); approximation ratios (DipGenie
inference/run.tsv); wall-clock time and peak memory of the inference stages.

usage: summarize.py   (reads $WORK/runs)
"""
import re,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK,DEPTHS,read
from phasing_metrics import hamming_error

RATIOS=('approximation_ratio','genotype_approximation_ratio','phase_approximation_ratio')

def resources(dest,method):
    seconds=rss=0
    for stage in (('counting','inference') if method=='VG' else ('inference',)):
        t=(dest/f'{stage}.resources.txt').read_text()
        h=list(map(float,re.search(r'Elapsed .*?: (\S+)',t).group(1).split(':')))
        seconds+=sum(x*60**i for i,x in enumerate(reversed(h)))
        rss=max(rss,int(re.search(r'Maximum resident set size \(kbytes\): (\d+)',t).group(1)))
    return f'{seconds:.1f}',f'{rss/1048576:.2f}'

def row(mode,depth,method):
    dest=WORK/'runs'/mode/depth/method
    m=read(dest/'metrics.json');s=read(dest/'sequence-metrics.json') if (dest/'sequence-metrics.json').exists() else {}
    na=s.get('phase_status')=='NO_DISTINGUISHABLE_DIPLOID_PAIR' or not s
    out=[f"{m[k]:.4f}" for k in ('SNP_precision','SNP_recall','SNP_F1','SV_precision','SV_recall','SV_F1')]
    out+=['NA']*3 if na else [f"{s['SER']['percent']:.2f}",f"{hamming_error(s)['percent']:.2f}",f"{s['phase_block_N50_bp']/1e6:.3f}"]
    ph={(k,n):v for k,n,v in (l.split('\t') for l in (dest/'phasing/phasing.tsv').read_text().split('\n') if l)} if (dest/'phasing/phasing.tsv').exists() else {}
    out+=[ph.get((k,n),'NA') for k in ('actual','roofline') for n in ('switch','hamming')]
    tsv=next((dest/'inference').rglob('run.tsv'),None) if method=='DipGenie-v2' else None
    kv=dict(l.rstrip('\n').split('\t',1) for l in open(tsv) if '\t' in l) if tsv else {}
    out+=[kv.get(k,'NA') for k in RATIOS]
    out+=resources(dest if method=='DipGenie-v2' else WORK/'runs/SR'/depth/method,method)
    return out

print('\t'.join(['mode','depth','method','SNP_P','SNP_R','SNP_F1','SV_P','SV_R','SV_F1','switch','hamming',
                 'phase_block_N50_Mb','switch_vcf','hamming_vcf','switch_rephased','hamming_rephased',
                 'rho','rho_cov','rho_ph','seconds','peak_GiB']))
for mode in ('mixed','SR'):
    for depth in DEPTHS:
        for method in ('VG','DipGenie-v2'):
            print('\t'.join([mode,depth,method,*row(mode,depth,method)]))
