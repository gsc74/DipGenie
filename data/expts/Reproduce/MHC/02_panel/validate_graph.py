#!/usr/bin/env python3
import hashlib
import json
from pathlib import Path
import sys
import pysam
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK as ROOT
manifest = json.loads((ROOT/'panel/manifest.json').read_text())
source = Path(sys.argv[1])
assert source.suffix == '.fa', 'Expected the reconstructed panel FASTA'
if True:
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
dest.write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps({k: v for k, v in result.items() if k != 'graph_to_input_names'}))
