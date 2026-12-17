#!/usr/bin/env python3
"""Export measured time and peak RSS for the inference/genotyping/assembly stages."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re


def parse_time(path, work, stage):
    raw = path.read_bytes()
    text = raw.decode()
    match = re.search(r'Elapsed \(wall clock\) time \(h:mm:ss or m:ss\):\s*(\S+)', text)
    status = re.search(r'Exit status:\s*(\d+)', text)
    rss = re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)', text)
    if not match or not status or int(status.group(1)) != 0:
        raise ValueError(f'Missing elapsed time or unsuccessful command: {path}')
    fields = match.group(1).split(':')
    if len(fields) not in (2, 3):
        raise ValueError(f'Unrecognized elapsed time in {path}')
    seconds = 0.0
    for field in fields:
        seconds = seconds * 60 + float(field)
    if seconds <= 0:
        raise ValueError(f'Nonpositive elapsed time in {path}')
    if not rss or int(rss.group(1)) <= 0:
        raise ValueError(f'Missing or nonpositive peak RSS in {path}')
    return dict(stage=stage, elapsed_seconds=round(seconds, 2),
                peak_rss_kib=int(rss.group(1)),
                source=str(path.relative_to(work)),
                source_sha256=hashlib.sha256(raw).hexdigest())


def sources(work, row, layout):
    method, mode, depth = (row[key] for key in ('method', 'mode', 'depth'))
    if method == 'hifiasm':
        dest = work / 'denovo/runs' / mode / depth / method
        stages = ('assembly',)
    else:
        source_mode = mode if method == 'DipGenie-v2' else 'SR'
        root = work
        if layout == 'archived':
            if method == 'DipGenie-v1':
                root /= 'allpanel-R10/v1'
            elif method == 'DipGenie-v2' and mode == 'mixed':
                root /= 'sr-hic'
        dest = root / 'runs' / source_mode / depth / method
        stages = ('counting', 'inference') if method == 'VG' else ('inference',)
    return [(stage, dest / f'{stage}.resources.txt') for stage in stages]


def collect(work, benchmark, output, layout):
    data = json.loads(benchmark.read_text())
    rows = []
    for row in data['rows']:
        components = [parse_time(path, work, stage)
                      for stage, path in sources(work, row, layout)]
        result = {key: row[key] for key in ('method', 'mode', 'depth', 'status')}
        peak_rss_kib = max(c['peak_rss_kib'] for c in components)
        result.update(elapsed_seconds=round(sum(c['elapsed_seconds'] for c in components), 2),
                      peak_rss_kib=peak_rss_kib,
                      peak_rss_gib=peak_rss_kib / 2**20,
                      components=components)
        if row['mode'] == 'mixed' and row['method'] != 'DipGenie-v2':
            result['reused_from_mode'] = 'SR'
        rows.append(result)
    export = dict(
        scope='Wall-clock time and peak RSS of the core inference, genotyping or assembly stages; not the complete pipeline',
        included={'DipGenie-v2': 'Read processing and joint inference, including native phasing',
                  'DipGenie-v1': 'Read processing and diploid inference, including native phasing',
                  'VG': 'KMC counting plus VG haplotype sampling',
                  'PanGenie': 'PanGenie genotyping', 'hifiasm': 'hifiasm assembly'},
        excluded=['Read extraction and subsampling', 'Panel construction and reference indexing',
                  'External read alignment', 'PAV variant calling',
                  'HapCUT2 fragment extraction and phasing', 'Evaluation'],
        requested_threads=64,
        timing_source='GNU time elapsed wall-clock field, at the precision recorded in each log',
        memory_source='GNU time maximum resident set size field on Linux, in KiB',
        memory_aggregation='Maximum peak RSS across the measured sequential stages, not their sum',
        memory_conversion='1 GiB = 2^20 KiB',
        reuse='DipGenie v1, VG and PanGenie reuse the SR inference/genotyping output for Hi-C phasing',
        depths=data['depths'], rows=rows)
    output.parent.mkdir(parents=True, exist_ok=True)
    for row in rows:
        for component in row['components']:
            component['archived_source'] = 'resource_logs/' + component['source']
            log = output.parent / component['archived_source']
            log.parent.mkdir(parents=True, exist_ok=True)
            raw = (work / component['source']).read_bytes()
            if hashlib.sha256(raw).hexdigest() != component['source_sha256']:
                raise ValueError(f'Resource log changed during collection: {component["source"]}')
            log.write_bytes(raw)
    output.write_text(json.dumps(export, indent=2) + '\n')
    with output.with_suffix('.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=[
            'method', 'mode', 'depth', 'status', 'elapsed_seconds',
            'peak_rss_kib', 'peak_rss_gib', 'reused_from_mode'])
        writer.writeheader()
        writer.writerows({key: row.get(key, '') for key in writer.fieldnames} for row in rows)
    print(f'Exported {len(rows)} runtime and peak RSS records to {output}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--layout', choices=('reproduction', 'archived'), default='reproduction',
                        help='Archived uses the directory layout of the original completed runs')
    args = parser.parse_args()
    collect(args.work, args.input, args.output, args.layout)
