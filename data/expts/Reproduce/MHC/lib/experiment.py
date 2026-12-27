#!/usr/bin/env python3
"""DipGenie v2.1 and VG + HapCUT2 on the HG002 MHC; all paths are relative to WORK."""
from collections import Counter
import argparse, json, os, shlex, shutil, subprocess, sys, tempfile
from pathlib import Path
from common import WORK as ROOT, HERE, THREADS, tool, read, save, digest as sha, run, shell
from phase import phase, score_phase
from pav import call_pav
REF=ROOT/'reference/CHM13v2.fa'
DOMAINS=ROOT/'truth'
PY=sys.executable
R_V2=int(os.environ.get('R_V2','18'))
TOP_H=int(os.environ.get('TOP_H','101'))
Q=lambda value:shlex.quote(str(value))

def check(path,value):
    assert sha(path)==value, f'Input changed: {path}'

def timed(label,argv,dest):
    return run(['/usr/bin/time','-v','-o',dest/(label+'.resources.txt'),*argv],dest/(label+'.log'))

def split_fasta(source, dest):
    import pysam
    with pysam.FastxFile(str(source)) as f:
        rows = [(r.name, r.sequence) for r in f]
    assert len(rows)==2 and all(len(seq)>1_000_000 for _,seq in rows), [(n,len(s)) for n,s in rows]
    for i, (_, seq) in enumerate(rows, 1):
        (dest/f'hap{i}.fa').write_text(f'>HG002_hap{i}\n{seq}\n')
    return [len(seq) for _,seq in rows]

def infer(method, depth, dest, mode):
    r=R_V2 if method=='DipGenie-v2' else None
    if (dest/'INFERRED.json').exists():
        receipt=read(dest/'INFERRED.json')
        if r is not None:
            assert receipt.get('R')==r, 'R changed; use a new WORK directory'
        if method=='DipGenie-v2':
            assert receipt['top_h']==TOP_H
            assert receipt['binary_sha256']==sha(Path(os.environ['DIPGENIE']))
        return
    reads = ROOT/'reads/SR'/depth
    r1, r2 = reads/'R1.fastq', reads/'R2.fastq'
    row = read(ROOT/'reads/SR/COMPLETE.json')['rows'][depth]
    save(dest/'inputs.json',dict(method=method,depth=depth,mode=mode,reads=row,R=r,
         panel_manifest_sha256=sha(ROOT/'panel/manifest.json'),
         graph_validation=read(ROOT/'graphs/sequence-validation.json'),
         processes_cpu_affinity=sorted(os.sched_getaffinity(0))))
    seconds = {}
    if method == 'DipGenie-v2':
        binary = Path(os.environ['DIPGENIE'])
        seconds['inference'] = timed('inference',[binary,'--gindex',ROOT/'graphs/dipgenie-index/graph.gindex',
            '--sr','-r1',r1,'-r2',r2,*(['--hic','-h1',ROOT/'reads/HiC'/depth/'R1.fastq',
            '-h2',ROOT/'reads/HiC'/depth/'R2.fastq'] if mode=='mixed' else []),
            '-t',str(THREADS),'-R',str(r),'--top-h',str(TOP_H),
            '--sample','HG002','--out',dest/'inference'],dest)
        shutil.copy2(dest/'inference/all-components.fa',dest/'haplotypes.fa')
    elif method == 'VG':
        vg = os.environ['VG']
        kmc = tool('KMC')
        (dest/'kmc').mkdir(exist_ok=True)
        (dest/'reads.list').write_text(f'{r1}\n{r2}\n')
        seconds['counting'] = timed('counting',[kmc,'-k29','-m16','-okff',f'-t{THREADS}','-hp',
            '@'+str(dest/'reads.list'),dest/'kmc/sample',dest/'kmc'],dest)
        seconds['inference'] = timed('inference',[vg,'haplotypes','--diploid-sampling','-v2',f'-t{THREADS}',
            '-i',ROOT/'graphs/vg-index/panel.hapl','-k',dest/'kmc/sample.kff',
            '-g',dest/'sample.gbz',ROOT/'graphs/vg-index/panel.gbz'],dest)
        with (dest/'haplotypes.fa').open('w') as out:
            subprocess.run([vg,'paths','-x',str(dest/'sample.gbz'),'-F','-S','recombination'],stdout=out,check=True)
    else:
        raise ValueError(method)
    receipt = dict(method=method,seconds=seconds,R=r,top_h=TOP_H if method=='DipGenie-v2' else None)
    if method=='DipGenie-v2':
        retained=list((dest/'inference').rglob('retained-panel.tsv'));assert len(retained)==1
        selected=set(retained[0].read_text().splitlines()[1:])
        panel=set(read(ROOT/'panel/manifest.json')['haplotypes'])|{'CHM13#0#MHC'}
        assert selected<=panel and len(selected)==TOP_H
        receipt['retained_paths']=len(selected)
        receipt['binary_sha256']=sha(Path(os.environ['DIPGENIE']))
    receipt['haplotype_lengths'] = split_fasta(dest/'haplotypes.fa',dest)
    save(dest/'INFERRED.json',receipt)

def genotypes(method,dest):
    return call_pav(dest)

def variants(path):
    import pysam
    counts = Counter()
    with pysam.VariantFile(str(path)) as f:
        assert list(f.header.samples)==['HG002']
        for r in f:
            gt = r.samples['HG002']['GT']
            counts[(r.contig,r.pos,r.ref,r.alts,tuple(sorted(gt,key=lambda x: -1 if x is None else x)))]+=1
    return counts

def alignment(depth):
    dest = ROOT/'reads/SR'/depth/'alignment'
    dest.mkdir(exist_ok=True)
    bam = dest/'reads.bam'
    if (dest/'COMPLETE.json').exists():
        check(bam,read(dest/'COMPLETE.json')['sha256'])
        return bam
    r1, r2 = dest.parent/'R1.fastq', dest.parent/'R2.fastq'
    ref = Path(os.environ.get('BWA_REFERENCE',REF))
    rg = Q('@RG\\tID:HG002.SR\\tSM:HG002\\tPL:ILLUMINA')
    seconds = shell(f'/usr/bin/time -v -o {Q(dest/"align.resources.txt")} bash -o pipefail -c '+Q(
         f'bwa-mem2 mem -Y -t48 -R {rg} {Q(ref)} {Q(r1)} {Q(r2)} | '
         f'samtools fixmate -m -@4 - - | samtools sort -@8 -m2G -T {Q(dest/"tmp")} -o {Q(dest/"sorted.bam")} -'),dest/'align.log')
    timed('markdup',['samtools','markdup','-@16',dest/'sorted.bam',bam],dest)
    run(['samtools','index','-@16',bam],dest/'index.log')
    run(['samtools','quickcheck',bam],dest/'index.log')
    save(dest/'COMPLETE.json',dict(sha256=sha(bam),align_seconds=seconds,paired_input_sha256={str(p):sha(p) for p in (r1,r2)}))
    return bam

def evaluate_variants(query,dest):
    evaluation = dest/'evaluation'
    if not (evaluation/'COMPLETE.json').exists():
        bcftools=shutil.which(tool('BCFTOOLS'))
        if bcftools is None:raise FileNotFoundError(tool('BCFTOOLS'))
        # The shared evaluator invokes bcftools by name. Resolve that name to
        # the configured executable without changing the Chromosome_1 workflow.
        with tempfile.TemporaryDirectory(prefix='mhc-evaluation-tools-') as directory:
            (Path(directory)/'bcftools').symlink_to(Path(bcftools).resolve())
            env=os.environ.copy();env['PATH']=directory+os.pathsep+env.get('PATH','')
            run([PY,HERE.parents[1]/'Reproduce/Chromosome_1/06_evaluation/evaluate.py','--query',query,'--reference',REF,
                '--truth-small',DOMAINS/'smvar.vcf.gz','--truth-sv',DOMAINS/'stvar.vcf.gz',
                '--bed-small',DOMAINS/'smvar.bed','--bed-sv',DOMAINS/'stvar.bed',
                '--sdf',ROOT/'reference/CHM13v2.sdf','--stratification',ROOT/'stratifications/CHM13-all-stratifications.tsv',
                '--sample','HG002','--gender','male','--threads',str(THREADS),'--rtg',tool('RTG'),
                '--truvari',os.environ['TRUVARI'],'--out',evaluation],dest/'evaluation.log',env=env)
    return read(evaluation/'metrics.json')

def evaluate(query,dest,phase_query=None):
    variant_metrics=evaluate_variants(query,dest)
    phasing = score_phase(phase_query or query,dest/'yak-phasing')
    phasing['method'] = ('yak trioeval on GIAB-masked consensus from the query VCF; '
                        'Q100 v1.1 chr6 parents; no truth-guided block reorientation')
    save(dest/'yak-phasing/metrics.json', phasing)
    metrics = dict(**variant_metrics,phasing=phasing,query_sha256=sha(query),
                   phase_query_sha256=sha(phase_query or query))
    save(dest/'metrics.json',metrics)
    save(dest/'COMPLETE.json',dict(status='PASS',metrics_sha256=sha(dest/'metrics.json')))
    return metrics


def worker(method,mode,depth):
    preflight=read(ROOT/'PREFLIGHT.json')
    assert preflight['status']=='PASS'
    assert preflight['methods']['DipGenie-v2']==dict(R=R_V2,retained_paths=TOP_H,top_h=TOP_H)

    if method=='DipGenie-v2' or mode=='SR':
        dest=ROOT/'runs'/mode/depth/method
        dest.mkdir(parents=True,exist_ok=True)
        infer(method,depth,dest,mode)
        query=genotypes(method,dest)
    else:
        # The baseline's genotypes come from SR alone. Hi-C affects phasing only.
        source=ROOT/'runs/SR'/depth/method
        assert (source/'INFERRED.json').exists(), 'Run the SR inference first'
        query=genotypes(method,source)
        dest=ROOT/'runs/mixed'/depth/method
        dest.mkdir(parents=True,exist_ok=True)
    phase_query=query
    if method=='VG':
        phase_query=phase(query,depth,dest/'HapCUT2',mode)
    from sequence_inputs import evaluate_inference
    evaluate_inference(method,mode,dest,phase_query)
    if (dest/'COMPLETE.json').exists():
        receipt=read(dest/'COMPLETE.json')
        assert receipt['metrics_sha256']==sha(dest/'metrics.json')
        assert read(dest/'metrics.json')['query_sha256']==sha(query)
        assert read(dest/'metrics.json')['phase_query_sha256']==sha(phase_query)
        return
    metrics=evaluate(query,dest,phase_query)
    metrics.update(method=method,mode=mode,depth=depth,
        caller='PAV 2.4.6')
    save(dest/'metrics.json',metrics)
    save(dest/'COMPLETE.json',dict(status='PASS',metrics_sha256=sha(dest/'metrics.json'),query_sha256=sha(query)))
    print(json.dumps({k:metrics[k] for k in ('method','mode','depth','SNP_F1','SV_F1')}))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('method',choices=['DipGenie-v2','VG'])
    p.add_argument('mode',choices=['SR','mixed'])
    p.add_argument('depth',choices=['2x','4x','8x','16x','32x','Total'])
    a=p.parse_args();worker(a.method,a.mode,a.depth)
