#!/usr/bin/env python3
"""Select MHC short-read pairs from a whole-genome bwa-mem2 SAM stream and make nested depth sets.

Same rules as chromosome 1 (Reproduce/Chromosome_1/03_reads): both primary mates aligned wholly inside
the region (chr6:28,381,555-33,301,857 on CHM13 v2.0); no MAPQ filter, trimming or mate rescue; one
pseudo-random rank per pair (blake2b, seed 42); nested prefixes whose aligned bases inside the region
reach d x region length (d = 1, 2, 4, 8, 16, 32), plus all pairs (Total); 1x is used for gene recovery only.
usage: bwa-mem2 mem -K 100000000 -t 64 -R ... chm13v2.0.fa R1 R2 | select_mhc.py --sam - --output DIR --sample NAME
"""
import argparse
import hashlib
import itertools
import json
import pathlib
import sys

import pysam

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]/'Chromosome_1/03_reads'))
from regions import REGIONS, query_intervals, union_length, nesting_members, pair_rank  # noqa: E402

REGION = REGIONS['MHC']
DEPTHS = [1, 2, 4, 8, 16, 32]


def primary_pair(records):
    primary = [r for r in records if not r.is_secondary and not r.is_supplementary]
    if len(primary) != 2 or not all(r.is_paired for r in primary):
        raise ValueError('Expected two primary paired records: '+records[0].query_name)
    primary.sort(key=lambda r: not r.is_read1)
    if not primary[0].is_read1 or not primary[1].is_read2:
        raise ValueError('Invalid mate flags: '+records[0].query_name)
    return primary


def inside_region(r):
    chrom, start, end = REGION
    return (not r.is_unmapped and r.reference_name == chrom and r.reference_start >= start
            and r.reference_end <= end and bool(query_intervals(r, REGION)))


def original(record, mate):
    s, q = record.get_forward_sequence(), record.get_forward_qualities()
    if s is None or q is None or len(s) != len(q):
        raise ValueError('Missing full read: '+record.query_name)
    return f'@{record.query_name}/{mate}\n{s}\n+\n'+''.join(chr(v+33) for v in q)+'\n'


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(8 << 20), b''):
            h.update(block)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sam', required=True)
    p.add_argument('--output', type=pathlib.Path, required=True)
    p.add_argument('--sample', required=True)
    p.add_argument('--seed', type=int, default=42)
    a = p.parse_args()
    out = a.output
    out.mkdir(parents=True, exist_ok=False)
    length = REGION[2]-REGION[1]
    ranked, records_of, all_pairs = [], {}, 0
    with pysam.AlignmentFile(a.sam, 'r') as sam:
        assert sam.get_reference_length(REGION[0]) >= REGION[2], 'Reference mismatch'
        for name, group in itertools.groupby(sam, key=lambda r: r.query_name):
            pair = primary_pair(list(group)); all_pairs += 1
            if not all(inside_region(r) for r in pair):
                continue
            if name in records_of:
                raise ValueError('Repeated or non-grouped read name: '+name)
            inside = sum(union_length(query_intervals(r, REGION)) for r in pair)
            raw = sum(len(r.query_sequence) for r in pair)
            records_of[name] = (original(pair[0], 1), original(pair[1], 2), inside, raw)
            ranked.append((pair_rank(a.seed, name), name, inside, raw))
            if all_pairs % 10000000 == 0:
                print(json.dumps(dict(all_pairs=all_pairs, selected=len(ranked))), file=sys.stderr, flush=True)
    available, buckets, total = nesting_members(ranked, length, DEPTHS)
    labels = [f'{d}x' for d in available]+['Total']
    handles, stats = {}, {}
    for label in labels:
        (out/'SR'/label).mkdir(parents=True)
        handles[label] = [open(out/'SR'/label/f'R{m}.fastq', 'w') for m in (1, 2)]
        stats[label] = dict(pairs=0, inside_bases=0, bases=0)
    with open(out/'membership.tsv', 'w') as members:
        members.write('readID\tfirst_depth\tinside_bases\traw_bases\n')
        for rank, name, inside, raw in sorted(ranked):
            r1, r2, _, _ = records_of[name]; bucket = buckets[name]
            members.write(f'{name}\t{labels[bucket]}\t{inside}\t{raw}\n')
            for label in labels[bucket:]:
                handles[label][0].write(r1); handles[label][1].write(r2)
                stats[label]['pairs'] += 1; stats[label]['inside_bases'] += inside; stats[label]['bases'] += raw
    for h in handles.values():
        for f in h:
            f.close()
    assert stats['Total']['inside_bases'] == total
    rows = {}
    for label in labels:
        d = out/'SR'/label
        rows[label] = dict(kind='SR', depth=label, **stats[label], depth_aligned=stats[label]['inside_bases']/length,
                           raw_depth=stats[label]['bases']/length,
                           R1_sha256_uncompressed=sha(d/'R1.fastq'), R2_sha256_uncompressed=sha(d/'R2.fastq'))
    receipt = dict(status='PASS', sample=a.sample, seed=a.seed, region='chr6:28381555-33301857', all_pairs=all_pairs,
                   selected_pairs=len(ranked), membership_sha256=sha(out/'membership.tsv'),
                   pair_selection='both primary mate spans wholly inside the MHC; no MAPQ filter or mate rescue',
                   coverage_basis='aligned primary M/=X query bases inside the MHC divided by its length',
                   nesting='blake2b(seed:readID) prefixes, nearest threshold, whole pairs', unavailable_depths=
                   [f'{d}x' for d in DEPTHS if d not in available], rows=rows)
    (out/'SR/COMPLETE.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps({k: v['depth_aligned'] for k, v in rows.items()}))


if __name__ == '__main__':
    main()
