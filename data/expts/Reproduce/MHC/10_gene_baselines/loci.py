#!/usr/bin/env python3
"""Target loci for COSIGT and Locityper: gene bodies of the 39 evaluated genes in the Immuannot annotation of the
CHM13 MHC, extended by 5 kb on each side (both tools fail on short loci, e.g. the 635 bp HLA-N body).

Writes loci.mhc.bed (coordinates on the MHC reference contig), loci.chr6.bed (CHM13 chr6) and
untargetable.txt (genes not annotated on CHM13; they cannot be genotyped by per-locus tools).
usage: loci.py <annotation.gtf.gz> <out_dir>
"""
import gzip, re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'06_evaluation'))
from genes import GENES  # noqa: E402

OFFSET = 28381554  # start of the MHC reference contig on CHM13 chr6 (0-based)
FLANK = 5000
gtf, out = sys.argv[1], Path(sys.argv[2])
loci = {}
for line in gzip.open(gtf, 'rt'):
    if line.startswith('#'):
        continue
    f = line.rstrip('\n').split('\t')
    if f[2] != 'gene':
        continue
    gene = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
    if gene in GENES:
        assert gene not in loci, ('Gene annotated twice on CHM13', gene)
        loci[gene] = (int(f[3])-1, int(f[4]))
rows = sorted((s, e, g) for g, (s, e) in loci.items())
assert all(a[1] <= b[0] for a, b in zip(rows, rows[1:])), 'Overlapping gene bodies'
rows = [(s-FLANK, e+FLANK, g) for s, e, g in rows]  # flanked loci may overlap neighbouring genes
out.mkdir(parents=True, exist_ok=True)
(out/'loci.mhc.bed').write_text(''.join(f'MHC\t{s}\t{e}\t{g}\n' for s, e, g in rows))
(out/'loci.chr6.bed').write_text(''.join(f'chr6\t{s+OFFSET}\t{e+OFFSET}\t{g}\n' for s, e, g in rows))
(out/'untargetable.txt').write_text(''.join(g+'\n' for g in GENES if g not in loci))
print(f'{len(rows)} loci; untargetable: {[g for g in GENES if g not in loci]}')
