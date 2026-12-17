#!/usr/bin/env python3
"""Extract real HG002 Revio MHC reads and make a nested, seed-42 depth series."""
import bisect, gzip, hashlib, json, os, subprocess, sys
from pathlib import Path
import pysam
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK as ROOT, DEPTHS, tool, run, read, save, digest as sha

SOURCE=Path(os.environ['HIFI_READS'])
DEST=ROOT/'reads/HiFi-SRR34290934'
START,END=28381554,33301857
LENGTH=END-START

def main():
    DEST.mkdir(parents=True,exist_ok=True)
    if (DEST/'COMPLETE.json').exists():return
    full=DEST/'MHC.unsampled.fastq'
    command=[tool('MINIMAP2'),
             '-ax','map-hifi','--secondary=no','-t','48',str(ROOT/'reference/CHM13v2.fa'),str(SOURCE)]
    if not (DEST/'EXTRACTED.json').exists():
        names=set();bases=0
        with (DEST/'alignment.log').open('w') as log, full.open('w') as out:
            process=subprocess.Popen(command,stdout=subprocess.PIPE,stderr=log)
            with pysam.AlignmentFile(process.stdout,'r') as stream:
                for rec in stream:
                    if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:continue
                    if rec.reference_name!='chr6' or rec.reference_start>=END or rec.reference_end<=START:continue
                    name=rec.query_name
                    assert name not in names;names.add(name)
                    seq=rec.get_forward_sequence();qual=pysam.array_to_qualitystring(rec.get_forward_qualities())
                    assert len(seq)==len(qual)
                    out.write(f'@{name}\n{seq}\n+\n{qual}\n');bases+=len(seq)
            assert process.wait()==0
        save(DEST/'EXTRACTED.json',dict(accession='SRR34290934',study='PRJNA1283554',
            sample='SAMN03283347 / HG002',platform='PacBio Revio',source=str(SOURCE),
            source_size=SOURCE.stat().st_size,source_sha256=sha(SOURCE),
            reads=len(names),bases=bases,region_bed0=['chr6',START,END],
            selection='Primary alignments overlapping the MHC on whole CHM13; full original reads retained',
            command=command,output_sha256=sha(full)))
    reads=[]
    with pysam.FastxFile(str(full)) as stream:
        for r in stream:reads.append((r.name,r.sequence,r.quality))
    reads.sort(key=lambda r:hashlib.blake2b(('42:'+r[0]).encode(),digest_size=16).digest())
    cumulative=[0]
    for _,seq,_ in reads:cumulative.append(cumulative[-1]+len(seq))
    rows=[]
    for depth in DEPTHS:
        if depth=='Total':n=len(reads)
        else:
            target=int(depth[:-1])*LENGTH
            j=min(len(reads),bisect.bisect_left(cumulative,target))
            n=min({j,max(0,j-1)},key=lambda x:abs(cumulative[x]-target))
        out=DEST/depth;out.mkdir(exist_ok=True);fastq=out/'HG002.fastq.gz'
        with fastq.open('wb') as raw,gzip.GzipFile(fileobj=raw,mode='wb',mtime=0,compresslevel=1) as gz:
            for name,seq,qual in reads[:n]:gz.write(f'@{name}\n{seq}\n+\n{qual}\n'.encode())
        (out/'read_ids.txt').write_text(''.join(r[0]+'\n' for r in reads[:n]))
        rows.append(dict(depth=depth,path=str(fastq),reads=n,bases=cumulative[n],actual_depth=cumulative[n]/LENGTH,sha256=sha(fastq)))
    report=dict(status='PASS',accession='SRR34290934',seed=42,nested=True,
        selection=read(DEST/'EXTRACTED.json'),rows=rows)
    save(DEST/'COMPLETE.json',report)
    print(json.dumps(report,indent=2),flush=True)

if __name__=='__main__':main()
