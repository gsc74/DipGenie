#!/usr/bin/env python3
"""Calculate and validate occurrence-weighted sequence QV against Q100."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path

K = 31
REFERENCE_ID = 'HG002-Q100-v1.1-chr6'
TRUTH_SHA256 = {
    'MATERNAL': 'f8308b16669454a413ce68eb4ccf543d6fe3b5e3d3fa91ebb0fc211334617cdb',
    'PATERNAL': 'bee6c6e7da210fb9291993d3533f40cd782b6c646d69168807f9aab35921db8e',
}


def from_counts(errors, total):
    assert isinstance(errors, int) and isinstance(total, int)
    assert 0 <= errors <= total
    rate = (None if not total else 1.0 if errors == total else
            -math.expm1(math.log1p(-errors / total) / K))
    return dict(error_kmer_occurrences=errors, total_kmer_occurrences=total,
                QV=None if rate is None else 'Inf' if not rate else -10 * math.log10(rate),
                estimated_base_error=rate)


def verify(qv, benchmark):
    data = json.loads(Path(qv).read_text())
    reference = json.loads(Path(benchmark).read_text())
    assert data['k'] == K
    assert data.get('reference_id') == REFERENCE_ID, 'QV must use the Q100 benchmark'
    assert data.get('truth_sha256') == TRUTH_SHA256, 'Q100 haplotype sequences differ'
    rows = data['rows']
    index = {(r['method'], r['mode'], r['depth']): r for r in rows}
    expected = {(r['method'], r['mode'], r['depth']): r for r in reference['rows']}
    assert len(index) == len(rows) == len(expected) and set(index) == set(expected)
    shared, scored = {}, 0

    def check(score):
        calculated = from_counts(score['error_kmer_occurrences'], score['total_kmer_occurrences'])
        for name in ('QV', 'estimated_base_error'):
            a, b = score[name], calculated[name]
            if b is None or isinstance(b, str):
                assert a == b, (name, a, b)
            else:
                assert a is not None and math.isclose(a, b, rel_tol=0, abs_tol=1e-12), (name, a, b)

    for key, row in index.items():
        source = expected[key]
        assert row['status'] == source['status'], key
        haps = row['haplotypes']
        assert len(haps) == 2
        assert Counter(h['sha256'] for h in haps) == Counter(source['sequence']['inputs'].values()), key
        for hap in haps:
            assert hap['total_kmer_occurrences'] == hap['windows']
            assert hap['windows'] <= hap['bases'] and hap['contigs'] >= 0
            check(hap)
            counts = (hap['error_kmer_occurrences'], hap['total_kmer_occurrences'])
            assert shared.setdefault(hap['sha256'], counts) == counts
        pair = row['pair']
        if row['status'] != 'COMPLETE':
            assert pair is None, key
            continue
        assert pair is not None and all(h['windows'] > 0 for h in haps), key
        for name in ('error_kmer_occurrences', 'total_kmer_occurrences'):
            assert pair[name] == sum(h[name] for h in haps), (key, name)
        check(pair)
        scored += 1
    return dict(status='PASS', scored_pairs=scored, unavailable_pairs=len(rows)-scored)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--qv', type=Path, required=True)
    parser.add_argument('--input', type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(verify(args.qv, args.input), indent=2))
