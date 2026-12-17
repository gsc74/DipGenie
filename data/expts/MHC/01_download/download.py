#!/usr/bin/env python3
"""Download and verify public inputs; --reads also downloads whole-genome reads."""
import argparse, csv, io, os
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK, THREADS, tool, run, digest, bundled_bytes

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--reads', action='store_true')
args=parser.parse_args()
out=WORK/'download';out.mkdir(parents=True,exist_ok=True)
read_defaults={
    'SR_R1':'SRR11321732_1.fastq', 'SR_R2':'SRR11321732_2.fastq',
    'HIC_R1':'HG002.HiC_2_NovaSeq_rep1_run2_S1_L001_R1_001.fastq.gz',
    'HIC_R2':'HG002.HiC_2_NovaSeq_rep1_run2_S1_L001_R2_001.fastq.gz',
    'HIFI_READS':'SRR34290934.fastq.gz',
}
read_paths={key:Path(os.environ.get(key,out/name)).resolve() for key,name in read_defaults.items()}
if args.reads:
    for key,path in read_paths.items():
        if path.exists():
            assert path.is_file() and path.stat().st_size>0, ('Empty or invalid configured read file',key,path)
        elif path!=(out/read_defaults[key]).resolve():
            raise FileNotFoundError(f'{key} points to a missing existing input: {path}')
    sr_present=[read_paths[key].is_file() for key in ('SR_R1','SR_R2')]
    if any(sr_present) and not all(sr_present):
        raise FileNotFoundError('Only one Illumina mate file exists; provide both SR_R1 and SR_R2 before continuing')
manifest_reads={name:read_paths[key] for key,name in read_defaults.items()}
with io.StringIO(bundled_bytes('01_download/sources.tsv').decode()) as stream:
    for row in csv.DictReader(stream,delimiter='\t'):
        if '.fastq' in row['name'] and not args.reads:continue
        dest=manifest_reads.get(row['name'],out/row['name'])
        if not dest.exists():
            partial=dest.with_name(dest.name+'.partial')
            run(['curl','-fL','--retry','10','--retry-delay','30','-C','-',
                 '-o',partial,row['url']],out/'download.log')
            assert partial.stat().st_size==int(row['bytes']), ('File size',partial)
            if row['checksum']!='-':
                alg,value=row['checksum'].split(':',1)
                assert digest(partial,alg)==value, ('Checksum',partial)
            partial.rename(dest)
        assert dest.stat().st_size==int(row['bytes']), ('File size',dest)
        if row['checksum']!='-':
            alg,value=row['checksum'].split(':',1)
            assert digest(dest,alg)==value, ('Checksum',dest)
        print('Verified',dest.name,flush=True)
if args.reads and not all(read_paths[key].is_file() for key in ('SR_R1','SR_R2')):
    run([tool('PREFETCH'),'--transport','http','--verify','yes','--max-size','500G',
         '-O',out,'SRR11321732'],out/'SRA.log')
    run([tool('FASTERQ_DUMP','fasterq-dump'),'--split-files','--threads',THREADS,
         '--temp',out/'sra-tmp','-O',out,out/'SRR11321732'],out/'SRA.log')
    assert all(read_paths[key].is_file() and read_paths[key].stat().st_size>0 for key in ('SR_R1','SR_R2'))

if args.reads and not read_paths['HIFI_READS'].exists():
    raw=out/'SRR34290934.fastq'
    if not raw.exists():
        run([tool('PREFETCH'),'--transport','http','--verify','yes','--max-size','500G',
             '-O',out,'SRR34290934'],out/'SRA.log')
        run([tool('FASTERQ_DUMP','fasterq-dump'),'--split-files','--threads',THREADS,
             '--temp',out/'sra-tmp','-O',out,out/'SRR34290934'],out/'SRA.log')
    import gzip,shutil
    target=read_paths['HIFI_READS']
    partial=target.with_name(target.name+'.partial')
    with raw.open('rb') as src,partial.open('wb') as stream,gzip.GzipFile(filename=target.name,mode='wb',fileobj=stream,mtime=0,compresslevel=1) as dest:
        shutil.copyfileobj(src,dest)
    partial.replace(target)
