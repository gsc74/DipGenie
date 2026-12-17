#!/usr/bin/env python3
"""Split forward GFA labels to at most 30 bases, preserving every walk string.

This replaces only the node-splitting step of v1's old gfa2gbwt converter.
All graph topology and panel paths come from VG's VCF/GBWT construction.
"""
from pathlib import Path
import re
import sys

source, dest = map(Path, sys.argv[1:])
segments, rest = {}, []
with source.open() as stream:
    for line in stream:
        fields = line.rstrip().split('\t')
        if fields[0] == 'S':
            assert fields[2] not in ('*', '')
            segments[fields[1]] = fields[2]
        else:
            rest.append(fields)
split, length = {}, {}
next_id = 1
with dest.open('w') as out:
    out.write('H\tVN:Z:1.1\n')
    for name, sequence in segments.items():
        ids = []
        for offset in range(0, len(sequence), 30):
            node = str(next_id); next_id += 1
            ids.append(node)
            out.write(f'S\t{node}\t{sequence[offset:offset+30]}\n')
        split[name] = ids
        length[name] = len(sequence)
        for a, b in zip(ids, ids[1:]):
            out.write(f'L\t{a}\t+\t{b}\t+\t0M\n')
    for fields in rest:
        if fields[0] == 'L':
            _, a, ao, b, bo, overlap = fields[:6]
            assert ao == bo == '+' and overlap in ('0M', '*')
            out.write(f'L\t{split[a][-1]}\t+\t{split[b][0]}\t+\t0M\n')
        elif fields[0] == 'W':
            assert '<' not in fields[6]
            path = fields[6].split('>')[1:]
            fields[6] = ''.join('>'+v for old in path for v in split[old])
            out.write('\t'.join(fields)+'\n')
        elif fields[0] == 'P':
            assert fields[1] in ('REF#0', 'REF#0#0', 'REF#0#REF#0'), fields[1]
            path = [part[:-1] for part in fields[2].split(',')]
            assert all(part.endswith('+') for part in fields[2].split(','))
            spelling = ''.join('>'+v for old in path for v in split[old])
            out.write(f'W\tREF\t0\tMHC\t0\t{sum(length[v] for v in path)}\t{spelling}\n')
