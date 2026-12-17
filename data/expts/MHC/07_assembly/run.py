#!/usr/bin/env python3
"""Matched-depth HiFi assembly; no panel or HG002 truth is supplied."""
import argparse, os, re, subprocess, sys, traceback
from pathlib import Path
import pysam
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK as ROOT,DEPTHS,THREADS,tool,read,save,digest as sha

DEST=ROOT/'denovo/runs'

def n50(lengths,expected=None):
    target=(sum(lengths) if expected is None else expected)/2
    total=0
    for length in sorted(lengths,reverse=True):
        total+=length
        if total>=target:return length
    return None

def finish(dest,source,haplotypes,unplaced=None):
    outputs={}
    for i,rows in enumerate(haplotypes,1):
        path=dest/f'hap{i}.fa'
        with path.open('w') as out:
            for name,seq in rows:out.write(f'>h{i}_{name}\n{seq}\n')
        outputs[str(path)]=sha(path)
    lengths=[len(seq) for rows in haplotypes for _,seq in rows]
    contigs=[len(piece) for rows in haplotypes for _,seq in rows for piece in re.split('N+',seq) if piece]
    stats=dict(status='PASS' if all(haplotypes) else 'NO_DIPLOID_OUTPUT',
        haplotype_records=[len(x) for x in haplotypes],haplotype_bases=[sum(len(s) for _,s in rows) for rows in haplotypes],
        sequence_N50=n50(lengths),contig_N50=n50(contigs),contig_NG50=n50(contigs,2*4920303),
        contig_definition='Maximal A/C/G/T runs, split at every N; NG50 denominator is 2 x MHC reference length.',
        source=source,outputs=outputs)
    if unplaced:
        with (dest/'unplaced.fa').open('w') as out:
            for name,seq in unplaced:out.write(f'>{name}\n{seq}\n')
        stats['unplaced_records']=len(unplaced);stats['unplaced_bases']=sum(len(s) for _,s in unplaced)
    save(dest/'ASSEMBLED.json',stats)
    print(dest,stats['status'],stats['haplotype_bases'],stats['contig_N50'],flush=True)

def execute(command,dest,label):
    env=os.environ.copy()
    # Tool executables are pinned through config.sh; dependencies are on PATH.
    with (dest/(label+'.log')).open('w') as log:
        process=subprocess.run(list(map(str,['/usr/bin/time','-v','-o',dest/(label+'.resources.txt'),*command])),
          cwd=dest,stdout=log,stderr=subprocess.STDOUT,env=env)
    if process.returncode:
        raise RuntimeError(f'{label} exited {process.returncode}; see {dest/(label+".log")}')

def hifiasm(depth,mode):
    dest=DEST/mode/depth/'hifiasm';dest.mkdir(parents=True,exist_ok=True)
    if (dest/'ASSEMBLED.json').exists():return
    receipt=read(ROOT/'reads/HiFi-SRR34290934/COMPLETE.json')
    row=next(r for r in receipt['rows'] if r['depth']==depth);assert sha(row['path'])==row['sha256']
    command=[tool('HIFIASM'),'-f0','-t64','-o','asm']
    if mode=='HiFi+HiC':
        command+=['--h1',ROOT/'reads/HiC'/depth/'R1.fastq',
                  '--h2',ROOT/'reads/HiC'/depth/'R2.fastq']
    command.append(row['path'])
    save(dest/'inputs.json',dict(HiFi=row,accession='SRR34290934',command=list(map(str,command)),
        mode=mode,depth=depth,version='0.25.0-r726',source_revision='ec9a8b222d149d25b7355e83765698640d59b189',
        uses_truth_or_panel=False))
    execute(command,dest,'assembly')
    prefix='asm.hic' if mode=='HiFi+HiC' else 'asm.bp'
    haplotypes=[]
    for hap in (1,2):
        file=dest/f'{prefix}.hap{hap}.p_ctg.gfa'
        rows=[]
        if file.exists():
            for line in file.open():
                a=line.rstrip().split('\t')
                if a[0]=='S':
                    assert a[2]!='*';rows.append((a[1],a[2].upper()))
        haplotypes.append(rows)
    finish(dest,'hifiasm native hap1/hap2 p_ctg output',haplotypes)

def main(depth):
    assert read(ROOT/'PREFLIGHT.json')['status']=='PASS'

    failures=[]
    jobs=[('HiFi','hifiasm',lambda:hifiasm(depth,'HiFi')),
          ('HiFi+HiC','hifiasm',lambda:hifiasm(depth,'HiFi+HiC'))]
    for mode,method,action in jobs:
        dest=DEST/mode/depth/method
        try:
            action()
            (dest/'FAILED.json').unlink(missing_ok=True)
        except Exception as exc:
            failure=dict(tool=method,mode=mode,depth=depth,stage='assembly',
                         error=str(exc),traceback=traceback.format_exc())
            failures.append(failure)
            save(dest/'FAILED.json',failure)
    from assembly_evaluation import evaluate
    for mode,tool,_ in jobs:
        dest=DEST/mode/depth/tool
        if (dest/'ASSEMBLED.json').exists():
            try:
                evaluate(dest)
                (dest/'FAILED.json').unlink(missing_ok=True)
            except Exception as exc:
                failure=dict(tool=tool,mode=mode,depth=depth,stage='evaluation',
                             error=str(exc),traceback=traceback.format_exc())
                failures.append(failure)
                save(dest/'FAILED.json',failure)
    save(ROOT/'denovo'/f'assembly-status-{depth}.json',dict(depth=depth,failures=failures))
    if failures:raise RuntimeError(failures)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('depth',choices=DEPTHS)
    args=parser.parse_args()
    main(args.depth)
