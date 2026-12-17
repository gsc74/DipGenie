#!/usr/bin/env python3
import hashlib
import json
from pathlib import Path
import sys
import pysam

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK as ROOT
manifest = json.loads((ROOT/'panel/manifest.json').read_text())
source = Path(sys.argv[1])
if source.suffix == '.fa':
    expected = {name: row['sha256'] for name, row in manifest['haplotypes'].items()}
    expected['CHM13#0#MHC'] = manifest['coordinate_reference']['sha256']
    found = {}
    name_mapping = {}
    with pysam.FastxFile(str(source)) as f:
        for r in f:
            # GBWT appends a zero fragment identifier to haplotype path names.
            # Accept that documented representation only for a known full path;
            # the complete sequence must still match the source assembly.
            name = r.name
            if name not in expected and name.endswith('#0') and name[:-2] in expected:
                name = name[:-2]
            assert name not in found
            name_mapping[r.name] = name
            found[name] = hashlib.sha256(r.sequence.upper().encode()).hexdigest()
    assert found.keys() == expected.keys(), (found.keys()-expected.keys(), expected.keys()-found.keys())
    assert found == expected, 'PGGB/GBWT changed at least one panel haplotype'
    result = dict(status='PASS', paths=len(found), all_path_sequences_identical=True,
                  HG002_in_panel=False, graph_to_input_names=name_mapping)
    dest = ROOT/'graphs/sequence-validation.json'
else:
    samples = {name.split('#')[0] for name in manifest['haplotypes']}
    counts = dict(records=0, missing_alleles=0, alleles_with_N=0)
    with pysam.VariantFile(str(source)) as f:
        assert set(f.header.samples) == samples and 'HG002' not in f.header.samples
        ref = pysam.FastaFile(str(ROOT/'panel/reference.fa'))
        previous_end = -1
        for r in f:
            assert r.contig == 'MHC'
            assert r.start >= previous_end, 'Overlapping PanGenie input records'
            assert r.ref.upper() == ref.fetch('MHC', r.start, r.start+len(r.ref)).upper()
            assert all(a and not a.startswith('<') and a != '*' for a in r.alleles)
            counts['alleles_with_N'] += sum('N' in a.upper() for a in r.alleles)
            for call in r.samples.values():
                gt = call['GT']
                assert len(gt) == 2 and (call.phased or gt[0] == gt[1]), 'Unphased panel'
                counts['missing_alleles'] += sum(a is None for a in gt)
            previous_end = r.start + len(r.ref)
            counts['records'] += 1
    assert counts['records'] > 0
    result = dict(status='PASS', samples=len(samples), HG002_in_panel=False,
                  non_overlapping=True, reference_alleles_match=True, **counts)
    dest = ROOT/'graphs/pangenie-validation.json'
dest.write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps({k: v for k, v in result.items() if k != 'graph_to_input_names'}))
