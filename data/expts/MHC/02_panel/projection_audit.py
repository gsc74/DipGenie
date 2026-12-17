#!/usr/bin/env python3
"""Compare full sequences represented by the input VCF and source assemblies."""
import hashlib
import json
from pathlib import Path
import pysam

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK as ROOT
manifest = json.loads((ROOT/'panel/manifest.json').read_text())
reference = pysam.FastaFile(str(ROOT/'panel/reference.fa')).fetch('MHC').upper()
pieces = {name: [] for name in manifest['haplotypes']}
previous = 0
records = 0
with pysam.VariantFile(str(ROOT/'graphs/pangenie-index/panel.vcf')) as vcf:
    for record in vcf:
        assert record.start >= previous
        shared = reference[previous:record.start]
        for sample, call in record.samples.items():
            for hap, allele in enumerate(call['GT'], 1):
                assert allele is not None
                pieces[f'{sample}#{hap}#MHC'].extend((shared, record.alleles[allele].upper()))
        previous = record.start + len(record.ref)
        records += 1

rows = []
for name, chunks in pieces.items():
    sequence = ''.join(chunks) + reference[previous:]
    with pysam.FastxFile(manifest['haplotypes'][name]['source']) as fasta:
        source = [record.sequence.upper() for record in fasta]
    assert len(source) == 1
    source = source[0]
    if sequence == source:
        comparison = 'identical_full_sequence'
    elif sequence in source:
        comparison = 'VCF_sequence_is_contiguous_subsequence_of_assembly'
    elif source in sequence:
        comparison = 'assembly_is_contiguous_subsequence_of_VCF_sequence'
    else:
        comparison = 'sequences_differ_beyond_simple_terminal_trimming'
    rows.append(dict(haplotype=name, comparison=comparison,
                     assembly_length=len(source), VCF_sequence_length=len(sequence),
                     VCF_sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest()))

result = dict(input_VCF_records=records, haplotypes=len(rows),
              comparison_counts={label: sum(r['comparison']==label for r in rows)
                                 for label in sorted({r['comparison'] for r in rows})},
              scope='Input VCF before PanGenie omits its two end-proximal records. '
                    'Full-sequence differences do not by themselves identify which variants were omitted.',
              rows=rows)
(ROOT/'graphs/VCF-projection-audit.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))
