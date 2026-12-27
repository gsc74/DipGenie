#!/usr/bin/env python3
"""Write the haplotype pair a per-locus tool selected for each target gene as two FASTAs.

$WORK/samples/<sample>/runs/SR/<depth>/<COSIGT|Locityper>/hap{1,2}.fa hold one record per target gene, named
after the gene, so that gene recovery compares each true gene only with the sequences selected for its locus.
usage: selected.py cosigt|locityper <sample> <depth>
"""
import csv, gzip, json, os, subprocess, sys
from pathlib import Path

tool, sample, depth = sys.argv[1:4]
W, GB = Path(os.environ['WORK']), Path(os.environ['GB'])
genes = [l.split('\t')[3] for l in (GB/'loci.mhc.bed').read_text().splitlines()]


def fasta(path):
    seqs, name = {}, None
    with (gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)) as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                name = line[1:].split()[0]; seqs[name] = []
            elif name:
                seqs[name].append(line)
    return {k: ''.join(v) for k, v in seqs.items()}


def cosigt():
    C = Path(os.environ['COSIGT_WORK'])
    for r in json.loads((C/'references/regions.json').read_text()):
        region = f"MHC_{r['start']}_{r['end']}"
        rows = list(csv.DictReader(open(C/f'runs/{sample}/{depth}/output/cosigt/{sample}/MHC/{region}/{region}.cosigt_genotype.tsv'),
                                   delimiter='\t'))
        assert len(rows) == 1, (r['gene'], rows)
        seqs = fasta(C/f'shared/bedtools/getfasta/MHC/{region}/{region}.fasta.gz')
        yield r['gene'], [(rows[0][f'haplotype.{n}'], seqs[rows[0][f'haplotype.{n}']]) for n in (1, 2)]


def locityper():
    L = GB/'locityper'
    for gene in genes:
        path = L/f'runs/{sample}/{depth}/gt/loci/{gene}/res.json.gz'
        if not path.exists():  # Locityper reported an error for this locus
            continue
        res = json.load(gzip.open(path, 'rt'))
        if 'genotype' not in res:  # too few reads to choose a genotype (e.g. at 1x)
            continue
        names = res['genotype'].split(',')
        assert len(names) == 2, (gene, res['genotype'])
        seqs = fasta(L/f'db/loci/{gene}/haplotypes.fa.gz')
        yield gene, [(n, seqs[n]) for n in names]


method = {'cosigt': 'COSIGT', 'locityper': 'Locityper'}[tool]
out = W/'samples'/sample/'runs/SR'/depth/method; out.mkdir(parents=True, exist_ok=True)
selected = dict(cosigt() if tool == 'cosigt' else locityper())
assert set(selected) <= set(genes)
for n in (1, 2):
    (out/f'hap{n}.fa').write_text(''.join(f'>{g}\n{selected[g][n-1][1]}\n' for g in genes if g in selected))
(out/'selected.json').write_text(json.dumps(dict(selected={g: [h for h, _ in selected[g]] for g in selected},
                                                 failed=[g for g in genes if g not in selected]), indent=2)+'\n')
print(method, sample, depth, f'{len(selected)}/{len(genes)} loci genotyped')
