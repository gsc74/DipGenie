#!/usr/bin/env python3
"""Check exported scores against their counts and shared evaluation settings."""
import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path


def close(actual, expected, tolerance=1e-6):
    assert actual is not None and math.isfinite(float(actual)), actual
    assert math.isclose(float(actual), expected, rel_tol=0, abs_tol=tolerance), (actual, expected)


def verify(path, allow_pending=False):
    data = json.loads(path.read_text())
    assert data['graph_paths'] == 109
    parameters=data['method_parameters']
    assert parameters == {'DipGenie-v2':dict(R=18,retained_paths=101,top_h=101)}
    depths = ('2x', '4x', '8x', '16x', '32x', 'Total')
    assert tuple(data['depths']) == depths
    pairs = [(method, mode) for method in ('DipGenie-v2', 'VG') for mode in ('SR', 'mixed')]
    rows = data['rows']
    index = {(r['method'], r['mode'], r['depth']): r for r in rows}
    assert len(rows) == len(index) == len(pairs)*len(depths)
    assert set(index) == {(method, mode, depth) for method, mode in pairs for depth in depths}
    hashes = defaultdict(set)
    incomplete_sequence = []
    for key, row in index.items():
        status = row['status']
        assert status in ('COMPLETE', 'PENDING', 'FAILED', 'NO_DIPLOID_OUTPUT', 'NO_CALLABLE_ASSEMBLY')
        if status == 'PENDING':
            assert allow_pending, key
        m = row.get('metrics', {})
        if status == 'COMPLETE':
            if row['method'] in parameters:
                expected=parameters[row['method']]
                assert row['R']==expected['R'] and row['panel_paths']==expected['retained_paths'],key
            snp = m['SNP_counts']
            truth = int(snp['TRUTH.TOTAL'])
            assert truth == int(snp['TRUTH.TP']) + int(snp['TRUTH.FN'])
            assert truth + m.get('SNP_not_assessed', {}).get('count', 0) == 15357
            assessed_query = int(snp['QUERY.TOTAL']) - int(snp['QUERY.UNK'])
            recall = int(snp['TRUTH.TP']) / truth
            precision = ((assessed_query - int(snp['QUERY.FP'])) / assessed_query
                         if assessed_query else 0)
            close(m['SNP_recall'], recall)
            close(m['SNP_precision'], precision)
            close(m['SNP_F1'], 2 * precision * recall / (precision + recall)
                  if precision + recall else 0)
            sv = m['SV']['refined']
            assert sv['TP-base'] + sv['FN'] == sv['base cnt'] == 88
            assert sv['TP-comp'] + sv['FP'] == sv['comp cnt']
            recall = sv['TP-base'] / 88
            precision = sv['TP-comp'] / sv['comp cnt'] if sv['comp cnt'] else 0
            close(m['SV_F1'], 2 * precision * recall / (precision + recall)
                  if precision + recall else 0, 1e-12)
            protocol = m['protocol']
            assert not protocol['query_callable_mask'] and protocol['max_small_allele'] == 10000
            for name, digest in protocol['input_sha256'].items():
                if Path(name).name in ('CHM13v2.fa', 'smvar.vcf.gz', 'stvar.vcf.gz',
                                      'smvar.bed', 'stvar.bed', 'CHM13-all-stratifications.tsv'):
                    hashes[Path(name).name].add(digest)
            if 'sequence' not in row:
                incomplete_sequence.append(key)
        for scores in (m.get('phasing', {}), row.get('sequence', {})):
            for metric in ('SER', 'Hamming', 'per_contig_hapmer_mismatch', 'global_hapmer_mismatch'):
                score = scores.get(metric, {})
                if score.get('percent') is not None:
                    num, den = score['numerator'], score['denominator']
                    assert 0 <= num <= den and den > 0, (key, metric)
                    close(score['percent'], 100 * num / den, 1e-10)
        seq = row.get('sequence', {})
        if 'Hamming' in seq:
            counts = seq.get('hapmer_counts', {})
            hamming = seq['Hamming']
            assert hamming['numerator'] == sum(min(v) for v in counts.values()), key
            assert hamming['denominator'] == sum(sum(v) for v in counts.values()), key
        if seq:
            assert seq['diploid_NG50_denominator_bp'] == 9840606
            assert seq.get('phase_block_total_bp', 0) <= seq['source_bases']
            for hap, bases in seq.get('MHC_aligned_reference_bp', {}).items():
                assert 0 <= bases <= 4920303
                close(seq['MHC_aligned_reference_percent'][hap], 100 * bases / 4920303, 1e-10)
    # The DipGenie v2.1 rows were evaluated with truth VCFs extracted without the 10 kb flank of the
    # earlier runs; records inside the MHC (and the BED files) are identical.
    equivalent = {'smvar.vcf.gz': {'27368316b80011bd67fdb2c59b99f8ade4c5f462d0f09a90434a2c7bf288e2cc',
                                   'bdcd67937a40b1c56f29c01a0f3a2ba1f2316440e00492143aa85d1c3d2890c3'},
                  'stvar.vcf.gz': {'61fa1d373b75d83b3607e5d444b3cdf3f18f1f928af442081bcb0fc1ba646d8d',
                                   '091058caed42b212fbfb4a0f6ef87ffafcc4aac8327f7e8325192cdb2f6a5a82'}}
    assert all(len(values) == 1 or values <= equivalent.get(name, set())
               for name, values in hashes.items()), dict(hashes)
    if not allow_pending:
        assert len(hashes) == 6 and not incomplete_sequence, incomplete_sequence
    for method in ('VG',):
        for depth in depths:
            sr, mixed = (index[method, mode, depth] for mode in ('SR', 'mixed'))
            if sr['status'] == mixed['status'] == 'COMPLETE':
                for metric in ('SNP_F1', 'SV_F1', 'SNP_counts'):
                    assert sr['metrics'][metric] == mixed['metrics'][metric], (method, depth, metric)
    return dict(status='PASS', outcomes=dict(Counter(r['status'] for r in rows)),
                sequence_metrics_pending=len(incomplete_sequence),
                shared_evaluation_files={name: sorted(values) if len(values) > 1 else next(iter(values)) for name, values in hashes.items()})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--allow-pending', action='store_true')
    args = parser.parse_args()
    print(json.dumps(verify(args.input, args.allow_pending), indent=2))
