"""Read-based phasing and the manuscript's fixed-mask yak evaluation."""
from collections import Counter, defaultdict, deque
import fcntl, gzip, math, os, shlex, subprocess, sys
from pathlib import Path
import pysam
from common import WORK, HERE, THREADS, tool, read, save, digest, run, shell

Q=lambda x:shlex.quote(str(x))
REF=WORK/'reference/CHM13v2.fa'
CACHE=WORK/'evaluation-cache'

def key(r):
    return r.contig,r.pos,r.ref,r.alts

def genotypes(path):
    with pysam.VariantFile(str(path)) as stream:
        return Counter((key(r),tuple(sorted(r.samples['HG002']['GT'],
            key=lambda v:-1 if v is None else v))) for r in stream)

def alignment(kind,depth):
    dest=WORK/'alignments'/kind/depth;dest.mkdir(parents=True,exist_ok=True)
    with (dest/'build.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        return _alignment(kind,depth,dest)

def _alignment(kind,depth,dest):
    bam=dest/'reads.bam'
    r1,r2=[WORK/'reads'/kind/depth/f'R{i}.fastq' for i in (1,2)]
    inputs={str(p):digest(p) for p in (r1,r2)}
    if (dest/'COMPLETE.json').exists():
        receipt=read(dest/'COMPLETE.json')
        assert receipt['inputs']==inputs and receipt['sha256']==digest(bam)
        return bam
    mapping_ref=Path(os.environ.get('BWA_REFERENCE',REF))
    with (WORK/'reference/index.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if not Path(str(mapping_ref)+'.bwt.2bit.64').exists():
            run([tool('BWA_MEM2','bwa-mem2'),'index',mapping_ref],dest/'index.log')
    bwa=Q(tool('BWA_MEM2','bwa-mem2'));sam=Q(tool('SAMTOOLS'))
    rg=Q('@RG\\tID:HG002.'+kind+'\\tSM:HG002\\tPL:ILLUMINA'+('\\tLB:HiC' if kind=='HiC' else ''))
    if kind=='HiC' and depth!='Total':
        full=alignment('HiC','Total')
        ids=dest/'read_ids.txt'
        with ids.open('w') as out,pysam.FastxFile(str(r1)) as stream:
            for record in stream:out.write(record.name.removesuffix('/1')+'\n')
        run([tool('SAMTOOLS'),'view','-b','-N',ids,'-o',dest/'sorted.bam',full],dest/'align.log')
    else:
        options='-5SPM -K100000000' if kind=='HiC' else '-Y'
        shell(f'{bwa} mem {options} -t48 -R {rg} {Q(mapping_ref)} {Q(r1)} {Q(r2)} | '
              f'{sam} fixmate -m -@4 - - | {sam} sort -@8 -m2G -T {Q(dest/"tmp")} '
              f'-o {Q(dest/"sorted.bam")} -',dest/'align.log')
    run([tool('SAMTOOLS'),'markdup','-c','-@16','-s',dest/'sorted.bam',bam],dest/'markdup.log')
    run([tool('SAMTOOLS'),'index','-@16',bam],dest/'index.log')
    run([tool('SAMTOOLS'),'quickcheck',bam],dest/'index.log')
    save(dest/'COMPLETE.json',dict(inputs=inputs,sha256=digest(bam),duplicates='marked, not removed'))
    return bam

def phase(source,depth,dest,mode):
    dest=Path(dest);dest.mkdir(parents=True,exist_ok=True)
    query=dest/'calls.vcf.gz'
    if (dest/'COMPLETE.json').exists():
        receipt=read(dest/'COMPLETE.json')
        assert receipt['source_sha256']==digest(source) and receipt['query_sha256']==digest(query)
        assert receipt['mode']==mode
        return query
    calls=dest/'calls.unphased.vcf'
    partial=0;het=0
    with pysam.VariantFile(str(source)) as src,calls.open('w') as out:
        assert list(src.header.samples)==['HG002']
        for line in str(src.header).splitlines():
            if line.startswith('##FORMAT=') and 'ID=GT,' not in line:continue
            out.write(line+'\n')
        for record in src:
            gt=record.samples['HG002']['GT']
            if None in gt:partial+=1;continue
            assert len(gt)==2
            het+=gt[0]!=gt[1]
            fields=str(record).rstrip().split('\t')
            fields[8]='GT';fields[9]='/'.join(map(str,sorted(gt)))
            out.write('\t'.join(fields)+'\n')
    hc=Path(os.environ['HAPCUT2_DIR']);phased=calls
    if het:
        kinds=('SR','HiC') if mode=='mixed' else ('SR',)
        for kind in kinds:
            options=['--hic','1'] if kind=='HiC' else (['--nf','1'] if mode=='mixed' else [])
            run([hc/'extractHAIRS',*options,'--indels','1','--ref',REF,'--bam',alignment(kind,depth),
                 '--VCF',calls,'--out',dest/(kind+'.fragments')],dest/(kind+'-fragments.log'))
        fragments=dest/'all.fragments'
        with fragments.open('wb') as out:
            for kind in kinds:
                with (dest/(kind+'.fragments')).open('rb') as stream:
                    import shutil
                    shutil.copyfileobj(stream,out)
        if fragments.stat().st_size:
            run([hc/'HAPCUT2',*(['--hic','1'] if mode=='mixed' else []),'--fragments',fragments,
                 '--VCF',calls,'--output',dest/'hapcut2.haplotype','--outvcf','1'],dest/'phasing.log')
            phased=dest/'hapcut2.haplotype.phased.VCF'
    converted=dest/'complete-phased.vcf'
    run([sys.executable,HERE/'05_baselines/hapcut2_vcf.py',calls,phased,converted],dest/'conversion.log')
    indexed=defaultdict(deque)
    with pysam.VariantFile(str(converted)) as stream:
        header=stream.header.copy()
        for record in stream:indexed[key(record)].append(record.copy())
    with pysam.VariantFile(str(source)) as stream,pysam.VariantFile(str(query),'wz',header=header) as out:
        for record in stream:
            if None in record.samples['HG002']['GT']:
                record.translate(header);out.write(record)
            else:out.write(indexed[key(record)].popleft())
    assert not any(indexed.values())
    pysam.tabix_index(str(query),preset='vcf',force=True)
    assert genotypes(source)==genotypes(query)
    save(dest/'COMPLETE.json',dict(source_sha256=digest(source),query_sha256=digest(query),
        mode=mode,genotypes_preserved=True,partial_genotypes_excluded_from_phasing_only=partial))
    return query

def prepare_cache():
    CACHE.mkdir(parents=True,exist_ok=True)
    with (CACHE/'build.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (CACHE/'COMPLETE.json').exists():return
        source=WORK/'download/hg002v1.1.fasta.gz'
        found=set();output=None
        with gzip.open(source,'rt') as stream:
            for line in stream:
                if line.startswith('>'):
                    if output:output.close();output=None
                    name=line[1:].split()[0]
                    if name in ('chr6_MATERNAL','chr6_PATERNAL'):
                        short='mat' if name.endswith('MATERNAL') else 'pat'
                        assert short not in found;found.add(short)
                        output=(CACHE/(short+'.fa')).open('w')
                if output:output.write(line)
        if output:output.close()
        assert found=={'mat','pat'}
        for short in ('mat','pat'):
            run([tool('YAK'),'count','-t',THREADS,'-o',CACHE/(short+'.yak'),CACHE/(short+'.fa')],CACHE/'build.log')
        with (CACHE/'chr6.fa').open('w') as out:
            run([tool('SAMTOOLS'),'faidx',REF,'chr6'],CACHE/'build.log',stdout=out)
        run([tool('SAMTOOLS'),'faidx',CACHE/'chr6.fa'],CACHE/'build.log')
        length=int((CACHE/'chr6.fa.fai').read_text().split()[1])
        intervals=sorted((int(a),int(b)) for c,a,b in
                        (line.split()[:3] for line in (WORK/'truth/smvar.bed').read_text().splitlines()) if c=='chr6')
        masks=[];end=0
        for a,b in intervals:
            if a>end:masks.append((end,a))
            end=max(end,b)
        if end<length:masks.append((end,length))
        (CACHE/'mask.bed').write_text(''.join(f'chr6\t{a}\t{b}\n' for a,b in masks))
        save(CACHE/'COMPLETE.json',dict(Q100_version='v1.1',source_sha256=digest(source),k=31,
            mask_sha256=digest(CACHE/'mask.bed'),scored_bp=length-sum(b-a for a,b in masks)))

def score_phase(query,dest):
    prepare_cache();dest=Path(dest);dest.mkdir(parents=True,exist_ok=True)
    if (dest/'metrics.json').exists():
        result=read(dest/'metrics.json');assert result['query_sha256']==digest(query);return result
    import bisect
    regions=[(int(a[1]),int(a[2])) for line in (WORK/'truth/smvar.bed').read_text().splitlines() if (a:=line.split())]
    starts=[a for a,b in regions];partial=0
    with pysam.VariantFile(str(query)) as variants:
        for record in variants:
            if record.contig!='chr6' or None not in record.samples['HG002']['GT']:continue
            i=bisect.bisect_left(starts,record.stop)-1
            if i>=0 and regions[i][1]>record.start:partial+=1
    if partial:
        result=dict(query_sha256=digest(query),status='PARTIAL_GENOTYPES_IN_SCORED_REGIONS',partial_records=partial,
                    SER=dict(numerator=None,denominator=None,percent=None),Hamming=dict(numerator=None,denominator=None,percent=None))
        save(dest/'metrics.json',result);return result
    with (dest/'haplotypes.fa').open('w') as out:

        for hap in (1,2):
            temp=dest/f'hap{hap}.fa'
            with temp.open('w') as stream:
                run([tool('BCFTOOLS'),'consensus','-s','HG002','-H',hap,'--mask',CACHE/'mask.bed',
                     '-f',CACHE/'chr6.fa',query],dest/'consensus.log',stdout=stream)
            with temp.open() as stream:
                for line in stream:out.write(f'>hap{hap}\n' if line.startswith('>') else line)
    with (dest/'trioeval.txt').open('w') as out:
        run([tool('YAK'),'trioeval','-c1','-d1','-t',THREADS,CACHE/'pat.yak',CACHE/'mat.yak',
             dest/'haplotypes.fa'],dest/'trioeval.log',stdout=out)
    result=dict(query_sha256=digest(query),mask_sha256=digest(CACHE/'mask.bed'))
    for line in (dest/'trioeval.txt').read_text().splitlines():
        a=line.split()
        if a and a[0] in ('W','H'):
            num,den=int(a[1]),int(a[2])
            result['SER' if a[0]=='W' else 'Hamming']=dict(numerator=num,denominator=den,
                percent=100*num/den if den else None)
    save(dest/'metrics.json',result)
    return result
