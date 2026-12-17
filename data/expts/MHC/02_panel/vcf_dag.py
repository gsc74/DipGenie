#!/usr/bin/env python3
"""Make a sequence-exact, forward DAG from nonoverlapping phased VCF records.

Each distinct allele has its own chain of labels of at most 30 bases. Common
reference intervals join consecutive variant sites. The reference and all
phased sample walks are written explicitly and checked against direct VCF
consensus before the graph is accepted.
"""
from array import array
from collections import Counter
import hashlib
import sys
from pathlib import Path
import pysam
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK, read, digest, finish, complete


def main():
    dest=WORK/'graphs/v1-index';dest.mkdir(parents=True,exist_ok=True)
    vcf=WORK/'graphs/pangenie-index/panel.vcf'
    ref=WORK/'panel/reference.fa'
    if complete(dest,[vcf,ref]):return
    with pysam.FastxFile(str(ref)) as f:
        records=list(f);assert len(records)==1
        reference=records[0].sequence.upper()
    with pysam.VariantFile(str(vcf)) as f:samples=list(f.header.samples)
    assert len(samples)==54 and 'HG002' not in samples
    names=['CHM13#0#MHC']+[f'{s}#{h}#MHC' for s in samples for h in (1,2)]
    walks={name:array('I') for name in names}
    hashes={name:hashlib.sha256() for name in names}
    lengths=Counter();next_id=1;edge_count=0;ends=[];sites=0
    path=dest/'panel.gfa'
    with path.open('w') as out:
        out.write('H\tVN:Z:1.1\n')
        def edge(a,b):
            nonlocal edge_count
            assert a<b
            out.write(f'L\t{a}\t+\t{b}\t+\t0M\n');edge_count+=1
        def block(strings,choices):
            nonlocal next_id,ends
            unique=list(dict.fromkeys(strings));chains={}
            for sequence in unique:
                assert sequence and set(sequence)<=set('ACGT')
                chain=[]
                for start in range(0,len(sequence),30):
                    node=next_id;next_id+=1;chain.append(node)
                    out.write(f'S\t{node}\t{sequence[start:start+30]}\n')
                for a,b in zip(chain,chain[1:]):edge(a,b)
                for a in ends:edge(a,chain[0])
                chains[sequence]=chain
            for name,choice in zip(names,choices):
                sequence=strings[choice]
                walks[name].extend(chains[sequence]);hashes[name].update(sequence.encode())
                lengths[name]+=len(sequence)
            ends=[chain[-1] for chain in chains.values()]
        previous=0
        with pysam.VariantFile(str(vcf)) as f:
            for record in f:
                assert record.contig=='MHC' and record.start>=previous
                assert reference[record.start:record.stop]==record.ref.upper()
                if record.start>previous:block([reference[previous:record.start]],[0]*len(names))
                choices=[0]
                for sample in samples:
                    call=record.samples[sample];gt=call['GT']
                    assert call.phased and len(gt)==2 and None not in gt
                    choices.extend(gt)
                block([a.upper() for a in record.alleles],choices)
                previous=record.stop;sites+=1
        if previous<len(reference):block([reference[previous:]],[0]*len(names))
        expected={r['haplotype']:r['VCF_sequence_sha256'] for r in
                  read(WORK/'graphs/VCF-projection-audit.json')['rows']}
        expected['CHM13#0#MHC']=hashlib.sha256(reference.encode()).hexdigest()
        for name in names:
            assert hashes[name].hexdigest()==expected[name],name
            sample,hap,contig=name.split('#')
            if sample=='CHM13':sample='REF';hap='0'
            else:hap=str(int(hap)-1)
            out.write(f'W\t{sample}\t{hap}\t{contig}\t0\t{lengths[name]}\t')
            out.write(''.join('>'+str(node) for node in walks[name])+'\n')
    finish(dest,[vcf,ref],[path],acyclic=True,paths=len(names),
           vertices=next_id-1,edges=edge_count,maximum_node_length=30,
           VCF_records=sites,all_VCF_haplotype_sequences_exact=True,
           source='Direct nonoverlapping VCF allele DAG; every edge has increasing node IDs',
           sequence_hashes={name:hashes[name].hexdigest() for name in names})


if __name__=='__main__':main()
