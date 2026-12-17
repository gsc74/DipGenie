#!/usr/bin/env python3
"""Verify the released DiGi panel and create PGGB input without test samples."""
from collections import defaultdict
import hashlib
import json
from pathlib import Path

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK as ROOT

def fasta(path):
    lines = path.read_text().splitlines()
    assert sum(s.startswith('>') for s in lines) == 1, path
    return lines[0][1:].split()[0], ''.join(lines[1:]).upper()

def digest(seq):
    return hashlib.sha256(seq.encode()).hexdigest()

def main():
    panel = ROOT / 'data/assemblies/panel_108_haps'
    expected = {}
    records = []
    for path in sorted(panel.glob('*.fa')):
        name, seq = fasta(path)
        sample, hap, contig = name.split('#')
        assert sample != 'HG002' and hap in ('1', '2') and contig == 'MHC'
        assert name not in expected and seq and not (set(seq) - set('ACGTN'))
        expected[name] = dict(length=len(seq), sha256=digest(seq), source=str(path))
        records.append((name, seq))
    assert len(expected) == 108 and len({n.split('#')[0] for n in expected}) == 54
    # The native DiGi GFA has haplotype metadata on nodes, rather than P/W paths.
    observed = defaultdict(lambda: {'hash': hashlib.sha256(), 'length': 0, 'segments': 0})
    gfa = ROOT / 'data/graphs/graph_108_haps.gfa'
    with gfa.open() as f:
        for line in f:
            row = line.rstrip().split('\t')
            if row[0] != 'S':
                continue
            tags = {x[:2]: x[5:] for x in row[3:] if x.startswith(('hp:Z:', 'rr:Z:'))}
            if 'hp' not in tags:
                continue
            name = tags['hp']
            assert name in expected and 'rr' in tags
            start, end = map(int, tags['rr'].split('-'))
            seq = row[2].upper()
            entry = observed[name]
            assert start == entry['length'] and len(seq) == end - start
            entry['hash'].update(seq.encode())
            entry['length'] = end
            entry['segments'] += 1
    assert observed.keys() == expected.keys()
    for name, entry in observed.items():
        assert entry['length'] == expected[name]['length'], name
        assert entry['hash'].hexdigest() == expected[name]['sha256'], name
    # The CHM13 path supplies a common coordinate reference, not another sample.
    ref = ROOT / 'reference/MHC.fa'
    _, seq = fasta(ref)
    assert len(seq) == 4920303
    records.insert(0, ('CHM13#0#MHC', seq))
    out = ROOT / 'panel/panel.109.fa'
    with out.open('w') as f:
        for name, sequence in records:
            f.write('>' + name + '\n')
            for i in range(0, len(sequence), 80):
                f.write(sequence[i:i+80] + '\n')
    (ROOT / 'panel/reference.fa').write_text('>MHC\n' + seq + '\n')
    report = dict(status='PASS', samples=54, reference_haplotypes=108,
                  HG002_in_panel=False, native_graph_sequences_match_assemblies=True,
                  native_graph=str(gfa), native_graph_sha256=hashlib.file_digest(gfa.open('rb'), 'sha256').hexdigest(),
                  coordinate_reference=dict(name='CHM13#0#MHC', source=str(ref),
                      interval_bed0=['chr6',28381554,33301857], length=len(seq), sha256=digest(seq)),
                  PGGB_input=str(out), PGGB_sequences=109,
                  PGGB_input_sha256=hashlib.file_digest(out.open('rb'), 'sha256').hexdigest(),
                  haplotypes=expected)
    (ROOT / 'panel/manifest.json').write_text(json.dumps(report, indent=2)+'\n')
    print('PASS: 108 haplotypes from 54 samples; no HG002; native GFA matches the assemblies.')

if __name__ == '__main__':
    main()
