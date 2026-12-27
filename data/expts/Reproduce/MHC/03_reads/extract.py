#!/usr/bin/env python3
"""Reconstruct the frozen nested MHC read sets from public paired FASTQs.

The manifest fixes both membership and output order. Sequence and quality are
unchanged; headers use the read identifier followed by /1 or /2. All twelve
output FASTQs must match the published uncompressed SHA-256 checksums.
"""
import argparse
import gzip
import hashlib
import io
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK, DEPTHS, digest, save, bundled_bytes, bundled_json


def records(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rb') as stream:
        while True:
            header = stream.readline()
            if not header:
                return
            sequence, plus, quality = (stream.readline().rstrip(b'\r\n') for _ in range(3))
            assert header.startswith(b'@') and plus.startswith(b'+'), f'Malformed FASTQ: {path}'
            assert sequence and len(sequence) == len(quality), f'Malformed sequence/quality: {path}'
            name = header.split()[0][1:]
            if name.endswith((b'/1', b'/2')):
                name = name[:-2]
            yield name, sequence, quality


def extract(kind, r1, r2, dest):
    expected = bundled_json('03_reads/expected_reads.json')
    manifest = bundled_bytes(f'03_reads/membership/{kind}.tsv.gz')
    manifest_digest = hashlib.sha256(manifest).hexdigest()
    assert manifest_digest == expected['membership_files'][f'{kind}.tsv.gz']
    with gzip.open(io.BytesIO(manifest), 'rt') as stream:
        assert next(stream).strip() == 'read_id\tfirst_depth_index'
        membership = [(name.encode(), int(level)) for name, level in
                      (line.rstrip().split('\t') for line in stream)]
    wanted = dict(membership)
    assert len(wanted) == len(membership)
    found = {}
    a, b = records(r1), records(r2)
    from itertools import zip_longest
    for left, right in zip_longest(a, b):
        assert left is not None and right is not None, 'Mate files differ in record count'
        assert left[0] == right[0], ('Mate identifiers differ', left[0], right[0])
        name = left[0]
        if name in wanted:
            assert name not in found, ('Duplicate selected read identifier', name)
            found[name] = (left, right)
    missing = wanted.keys()-found.keys()
    assert not missing, f'{len(missing)} selected pairs missing; first: {next(iter(missing), None)}'
    dest.mkdir(parents=True, exist_ok=True)
    outputs = {}
    for index, depth in enumerate(DEPTHS):
        out = dest/depth
        out.mkdir(exist_ok=True)
        paths = [out/f'R{mate}.fastq' for mate in (1, 2)]
        if any(p.exists() for p in paths):
            row = next(r for r in expected['rows'] if r['kind'] == kind and r['depth'] == depth)
            if all(p.exists() and digest(p) == row[f'R{m}_sha256_uncompressed']
                   for m, p in enumerate(paths, 1)):
                outputs[depth] = row
                continue
            raise ValueError(f'Existing output differs: {out}; use a fresh output directory')
        hashes = [hashlib.sha256(), hashlib.sha256()]
        counts = bases = 0
        with paths[0].with_suffix('.fastq.partial').open('wb') as left, \
             paths[1].with_suffix('.fastq.partial').open('wb') as right:
            for name, first in membership:
                if first > index:
                    continue
                counts += 1
                for mate, (record, stream) in enumerate(zip(found[name], (left, right)), 1):
                    _, sequence, quality = record
                    block = b'@'+name+b'/'+str(mate).encode()+b'\n'+sequence+b'\n+\n'+quality+b'\n'
                    stream.write(block); hashes[mate-1].update(block); bases += len(sequence)
        row = next(r for r in expected['rows'] if r['kind'] == kind and r['depth'] == depth)
        assert (counts, bases) == (row['pairs'], row['bases'])
        for mate, path in enumerate(paths, 1):
            assert hashes[mate-1].hexdigest() == row[f'R{mate}_sha256_uncompressed'], (kind, depth, mate)
            path.with_suffix('.fastq.partial').rename(path)
        outputs[depth] = row
        print(f'PASS {kind} {depth}: {counts:,} pairs; both FASTQ checksums match', flush=True)
    save(dest/'COMPLETE.json', dict(status='PASS', membership_sha256=manifest_digest,
         selected_pairs=len(membership), rows=outputs))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('kind', choices=['SR', 'HiC'])
    parser.add_argument('r1', type=Path)
    parser.add_argument('r2', type=Path)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    extract(args.kind, args.r1, args.r2, args.out or WORK/'reads'/args.kind)
