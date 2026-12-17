"""Assembly contiguity, hap-mer phasing and MHC reference coverage.

All assemblies use the same Q100 hap-mer databases and Merqury parameters.
No missing assembly sequence is filled from the reference. N50 describes
assembled sequence, while NG50 uses the fixed diploid MHC reference length.
"""
from collections import Counter
import math,os,re
from pathlib import Path
import pysam
from common import WORK,THREADS,START,END,LENGTH,tool,read,save,digest,run
from phasing_metrics import hamming_error

def n50(lengths,denominator=None):
    total=0;target=(sum(lengths) if denominator is None else denominator)/2
    for size in sorted(lengths,reverse=True):
        total+=size
        if total>=target:return size
    return None

def union_length(intervals):
    end=-1;total=0
    for a,b in sorted(intervals):
        total+=max(0,b-max(a,end));end=max(end,b)
    return total

def score(hap1,hap2,dest,global_orientation=True):
    dest=Path(dest);dest.mkdir(parents=True,exist_ok=True)
    inputs={str(p):digest(p) for p in (hap1,hap2)}
    if (dest/'COMPLETE.json').exists():
        receipt=read(dest/'COMPLETE.json');assert receipt['inputs']==inputs
        result=read(dest/'metrics.json')
        result['Hamming']=hamming_error(result)
        return result
    lengths=[];contigs=[];hap_sequences=[];sequence_count=[]
    fasta=dest/'contigs.fa'
    with fasta.open('w') as out:
        for hap,path in enumerate((hap1,hap2),1):
            sequences=[];count=0
            with pysam.FastxFile(str(path)) as f:
                for record in f:
                    seq=record.sequence.upper();sequences.append(seq);lengths.append(len(seq));count+=1
                    for j,piece in enumerate(re.findall('[ACGT]+',seq)):
                        name=f'h{hap}_{count}_{j}'
                        out.write(f'>{name}\n{piece}\n');contigs.append(len(piece))
            hap_sequences.append(Counter(sequences));sequence_count.append(count)
    result=dict(source_records=sequence_count,source_bases=sum(lengths),contig_count=len(contigs),
        sequence_N50_bp=n50(lengths),contig_N50_bp=n50(contigs),contig_NG50_bp=n50(contigs,2*LENGTH),
        diploid_NG50_denominator_bp=2*LENGTH,
        contig_definition='Maximal A/C/G/T runs; split at N and other ambiguous letters',
        region='MHC-enriched assembly output; aligned coverage clipped to chr6:28381555-33301857',
        inputs=inputs,global_orientation_evaluable=global_orientation)
    if not contigs:
        result['status']='NO_ASSEMBLED_SEQUENCE'
        save(dest/'metrics.json',result)
        save(dest/'COMPLETE.json',dict(inputs=inputs,status=result['status']))
        return result
    cache=Path(os.environ.get('YAK_CACHE',WORK/'evaluation-cache'))
    with (dest/'trioeval.txt').open('w') as out:
        run([tool('YAK'),'trioeval','-c1','-d1','-t',THREADS,cache/'pat.yak',cache/'mat.yak',
             fasta],dest/'trioeval.log',stdout=out)
    counts={1:[0,0],2:[0,0]}
    for line in (dest/'trioeval.txt').read_text().splitlines():
        fields=line.split()
        if fields and fields[0] in ('W','H'):
            num,den=map(int,fields[1:3]);key='SER' if fields[0]=='W' else 'per_contig_hapmer_mismatch'
            result[key]=dict(numerator=num,denominator=den,percent=100*num/den if den else None)
        if fields and fields[0]=='S':
            hap=int(fields[1][1]);counts[hap][0]+=int(fields[2]);counts[hap][1]+=int(fields[3])
    result['hapmer_counts']=counts
    if hap_sequences[0]==hap_sequences[1] or not all(sequence_count):
        result['phase_status']='NO_DISTINGUISHABLE_DIPLOID_PAIR'
        for key in ('SER','per_contig_hapmer_mismatch'):
            if key in result:result[key]['percent']=None
    else:result['phase_status']='EVALUABLE'
    result['Hamming']=hamming_error(result)
    mer=WORK/'evaluation-cache/merqury';lookup=Path(os.environ['MERYL_DIR'])/'meryl-lookup'
    with (dest/'markers.bed').open('w') as out:
        run([lookup,'-bed','-sequence',fasta,'-mers',mer/'mat.only.meryl',mer/'pat.only.meryl',
             '-labels','mat','pat'],dest/'merqury.log',stdout=out)
    prefix=dest/'blocks.100_20000'
    if (dest/'markers.bed').stat().st_size:
        run(['java','-Xmx4g','-jar',Path(os.environ['MERQURY'])/'trio/bedMerToPhaseBlock.jar',
             dest/'markers.bed',prefix,100,20000,'F'],dest/'merqury.log')
    bed=Path(str(prefix)+'.phased_block.bed')
    blocks=[]
    if bed.exists():
        for line in bed.read_text().splitlines():
            if line.startswith('#') or not line.strip():continue
            fields=line.split();start,end=int(fields[1]),int(fields[2])
            if fields[3]!='gap':blocks.append(end-start)
    result.update(phase_block_N50_bp=n50(blocks),phase_block_NG50_bp=n50(blocks,2*LENGTH),
        phase_block_count=len(blocks),phase_block_total_bp=sum(blocks),
        phase_block_parameters='Merqury: 100 short-range switches in 20,000 bp; blocks cannot cross contig boundaries')
    if result['phase_status']!='EVALUABLE':
        result['phase_block_N50_bp']=result['phase_block_NG50_bp']=None
    reference=Path(os.environ.get('EVAL_REFERENCE',WORK/'reference/CHM13v2.fa'))
    with (dest/'alignment.paf').open('w') as out:
        run([tool('MINIMAP2'),'--secondary=no','-x','asm20','-c','-t',THREADS,reference,fasta],
            dest/'alignment.log',stdout=out)
    covered={1:[],2:[]}
    for line in (dest/'alignment.paf').open():
        a=line.rstrip().split('\t')
        if a[5]!='chr6':continue
        hap=int(a[0][1]);pos=int(a[7]);cigar=next((v[5:] for v in a[12:] if v.startswith('cg:Z:')),None)
        assert cigar
        for count,op in re.findall(r'(\d+)([MIDNSHP=X])',cigar):
            count=int(count)
            if op in 'M=X':
                start,end=max(pos,START),min(pos+count,END)
                if start<end:covered[hap].append((start,end))
            if op in 'MDN=X':pos+=count
    result['MHC_aligned_reference_bp']={h:union_length(rows) for h,rows in covered.items()}
    result['MHC_aligned_reference_percent']={h:100*n/LENGTH for h,n in result['MHC_aligned_reference_bp'].items()}
    result['status']='PASS'
    save(dest/'metrics.json',result)
    save(dest/'COMPLETE.json',dict(status='PASS',inputs=inputs,metrics_sha256=digest(dest/'metrics.json')))
    return result
