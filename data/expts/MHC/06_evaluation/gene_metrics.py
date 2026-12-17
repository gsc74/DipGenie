"""Alignment identity, lengths and one-to-one matching of MHC gene copies."""
import re
from fractions import Fraction
import json
from collections import defaultdict


PAIRED_GENE_DEFINITION = (
    'A gene is eligible when Q100 has exactly one maternal and one paternal annotation. '
    'Both distinct predicted copies from the existing one-to-one assignment must meet '
    'the stated alignment criterion. Missing matches fail; singleton truth genes are '
    'excluded. This measures sequence recovery, not assignment to output haplotypes '
    'or phase between genes.'
)


def parse_alignment(line):
    fields = line.rstrip().split('\t')
    assert len(fields) >= 12, line
    qlen, qs, qe = map(int, fields[1:4])
    tlen, ts, te, matches, columns = map(int, fields[6:11])
    tags = dict(field.split(':', 2)[::2] for field in fields[12:])
    assert 'cg' in tags and re.fullmatch(r'(\d+[=XID])+', tags['cg']), tags
    cigar = [(int(n), op) for n, op in re.findall(r'(\d+)([=XID])', tags['cg'])]
    assert sum(n for n, op in cigar if op in '=XI') == qe-qs
    assert sum(n for n, op in cigar if op in '=XD') == te-ts
    assert sum(n for n, op in cigar) == columns
    assert sum(n for n, op in cigar if op == '=') == matches
    assert 0 <= qs < qe <= qlen and 0 <= ts < te <= tlen and columns > 0
    return dict(query=fields[0], truth=fields[5], query_length=qlen,
                truth_length=tlen, query_start=qs, query_end=qe,
                truth_start=ts, truth_end=te, strand=fields[4],
                matches=matches, alignment_length=columns,
                identity_percent=100*matches/columns,
                alignment_length_ratio=columns/tlen,
                truth_aligned_percent=100*(te-ts)/tlen,
                query_aligned_percent=100*(qe-qs)/qlen,
                full_length=(qs == ts == 0 and qe == qlen and te == tlen),
                identity_ge_99_9=(1000*matches >= 999*columns),
                perfect_identity=(matches == columns), cigar=tags['cg'])


def assign_copies(truth, predicted, alignments):
    """Maximize summed identities; no inferred or truth copy is used twice.

    With two copies this compares the two pairings described by Mishra et al.
    Missing calls remain unmatched. Identity ties prefer full-length alignments,
    then greater aligned truth fraction. Exact fractions ensure that a secondary
    criterion cannot outweigh even a small identity difference. The subset DP has
    at most four states for genes with two truth copies.
    """
    zero = (Fraction(0), 0, Fraction(0))
    states = {0: (zero, {})}
    for j, query in enumerate(predicted):
        updated = dict(states)
        for mask, (total, assignment) in states.items():
            for i, target in enumerate(truth):
                if mask & (1 << i):
                    continue
                value = alignments.get((target['key'], query['key']))
                if value is None or value['matches'] == 0:
                    continue
                weight = (Fraction(value['matches'], value['alignment_length']),
                          int(value['full_length']),
                          Fraction(value['truth_end']-value['truth_start'], value['truth_length']))
                score = tuple(a+b for a, b in zip(total, weight))
                new_mask = mask | (1 << i)
                if new_mask not in updated or score > updated[new_mask][0]:
                    updated[new_mask] = (score, {**assignment, i: j})
        states = updated
    assignments = max(states.values(), key=lambda x: x[0])[1]
    results = []
    used = set()
    for i, target in enumerate(truth):
        j = assignments.get(i)
        query = predicted[j] if j is not None else None
        match = alignments.get((target['key'], query['key'])) if query else None
        if query:
            used.add(query['key'])
        results.append(dict(gene=target['gene'], truth=target,
                            predicted=query, alignment=match))
    return results, [q for q in predicted if q['key'] not in used]


def summarize(records):
    n = len(records)
    assert n > 0
    counts = dict(perfect_identity=0, identity_99_9_to_100=0,
                  identity_95_to_99_9=0, identity_below_95=0, no_aligned_call=0,
                  identity_ge_99_9=0, full_length=0, full_length_ge_99_9=0)
    for record in records:
        a = record['alignment']
        if a is None:
            counts['no_aligned_call'] += 1
            continue
        if a['perfect_identity']:
            counts['perfect_identity'] += 1
        elif a['identity_ge_99_9']:
            counts['identity_99_9_to_100'] += 1
        elif a['identity_percent'] >= 95:
            counts['identity_95_to_99_9'] += 1
        else:
            counts['identity_below_95'] += 1
        counts['identity_ge_99_9'] += int(a['identity_ge_99_9'])
        counts['full_length'] += int(a['full_length'])
        counts['full_length_ge_99_9'] += int(a['full_length'] and a['identity_ge_99_9'])
    assert sum(counts[k] for k in ('perfect_identity', 'identity_99_9_to_100',
               'identity_95_to_99_9', 'identity_below_95', 'no_aligned_call')) == n
    return dict(denominator=n, counts=counts,
                percent={key: 100*value/n for key, value in counts.items()})


def summarize_pairs(records):
    """Count genes for which both assigned copies meet an alignment criterion."""
    groups = defaultdict(list)
    for record in records:
        groups[record['gene']].append(record)
    eligible, excluded = [], []
    counts = dict(identity_ge_99_9=0, full_length_ge_99_9=0, perfect_identity=0)
    for gene, copies in sorted(groups.items()):
        parents = sorted(copy['truth']['haplotype'] for copy in copies)
        if parents != ['MATERNAL', 'PATERNAL']:
            excluded.append(gene)
            continue
        eligible.append(gene)
        if any(copy['alignment'] is None for copy in copies):
            continue
        assert len({copy['predicted']['key'] for copy in copies}) == 2, gene
        alignments = [copy['alignment'] for copy in copies]
        identity_pass = all(a['identity_ge_99_9'] for a in alignments)
        counts['identity_ge_99_9'] += identity_pass
        counts['full_length_ge_99_9'] += identity_pass and all(a['full_length'] for a in alignments)
        counts['perfect_identity'] += all(a['perfect_identity'] for a in alignments)
    n = len(eligible)
    return dict(denominator=n, eligible_genes=eligible, excluded_genes=excluded,
                counts=counts, percent={key: 100*value/n if n else None
                                        for key, value in counts.items()})


def verify(path, benchmark):
    data = json.loads(path.read_text())
    inputs = json.loads(benchmark.read_text())
    truth = {g['key']: g for g in data['truth_genes']}
    assert len(truth) == len(data['truth_genes']) == data['truth_copy_count'] == 71
    assert data['truth_self_check'] == dict(copies=71, full_length_perfect=71)
    assert data['paired_gene_definition'] == PAIRED_GENE_DEFINITION
    assert data['truth_sha256'] == {
        'MATERNAL': 'f8308b16669454a413ce68eb4ccf543d6fe3b5e3d3fa91ebb0fc211334617cdb',
        'PATERNAL': 'bee6c6e7da210fb9291993d3533f40cd782b6c646d69168807f9aab35921db8e',
    }
    assert all(g['source_sha256'] == data['truth_sha256'][g['haplotype']] for g in truth.values())
    original = {(r['method'], r['mode'], r['depth']): r for r in inputs['rows']}
    rows = {(r['method'], r['mode'], r['depth']): r for r in data['rows']}
    assert set(rows) == set(original) and len(rows) == len(data['rows']) == 60
    for key, row in rows.items():
        source = original[key]
        assert row['status'] == source['status'], key
        assert {f['path']: f['sha256'] for f in row['files']} == source['sequence']['inputs'], key
        if row['status'] != 'COMPLETE':
            assert row['summary'] is None and row['genes'] == []
            assert row['paired_summary'] is None
            continue
        predicted = [g['predicted'] for g in row['genes'] if g['predicted'] is not None]+row['extra_calls']
        for query in predicted:
            assert query['haplotype'] in ('1', '2')
            expected = row['files'][int(query['haplotype'])-1]
            assert query['source_sha256'] == expected['sha256']
        assert len(row['genes']) == len(truth)
        assert {g['truth']['key'] for g in row['genes']} == set(truth)
        used = set()
        for gene in row['genes']:
            assert gene['truth'] == truth[gene['truth']['key']]
            a, query = gene['alignment'], gene['predicted']
            if a is None:
                assert query is None
                continue
            assert query['gene'] == gene['gene'] == gene['truth']['gene']
            assert query['key'] not in used
            used.add(query['key'])
            assert a['truth_length'] == gene['truth']['length']
            assert a['query_length'] == query['length']
            assert a['truth'] == gene['truth']['id'] and a['query'] == query['id']
            assert 0 <= a['truth_start'] < a['truth_end'] <= a['truth_length']
            assert 0 <= a['query_start'] < a['query_end'] <= a['query_length']
            cigar = [(int(n), op) for n, op in re.findall(r'(\d+)([=XID])', a['cigar'])]
            assert sum(n for n, op in cigar) == a['alignment_length']
            assert sum(n for n, op in cigar if op == '=') == a['matches']
            assert sum(n for n, op in cigar if op in '=XD') == a['truth_end']-a['truth_start']
            assert sum(n for n, op in cigar if op in '=XI') == a['query_end']-a['query_start']
            assert a['identity_percent'] == 100*a['matches']/a['alignment_length']
            assert a['alignment_length_ratio'] == a['alignment_length']/a['truth_length']
            assert a['truth_aligned_percent'] == 100*(a['truth_end']-a['truth_start'])/a['truth_length']
            assert a['query_aligned_percent'] == 100*(a['query_end']-a['query_start'])/a['query_length']
            assert a['identity_ge_99_9'] == (1000*a['matches'] >= 999*a['alignment_length'])
            assert a['perfect_identity'] == (a['matches'] == a['alignment_length'])
            assert a['full_length'] == (a['query_start'] == a['truth_start'] == 0 and
                a['query_end'] == a['query_length'] and a['truth_end'] == a['truth_length'])
        assert row['summary'] == summarize(row['genes']), key
        assert row['paired_summary'] == summarize_pairs(row['genes']), key
        assert row['paired_summary']['denominator'] == 35, key
        assert row['paired_summary']['excluded_genes'] == ['HLA-DRB4'], key
    return data
