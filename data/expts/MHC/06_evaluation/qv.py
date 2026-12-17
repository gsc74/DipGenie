#!/usr/bin/env python3
"""Reproduce sequence QV against both HG002 Q100 v1.1 chromosome 6 haplotypes."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
from qv_metrics import K, REFERENCE_ID, TRUTH_SHA256, from_counts, verify


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(8 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    temporary.replace(path)


def fasta_stats(path):
    sequences, parts = [], []
    with path.open() as stream:
        for line in stream:
            if line.startswith('>'):
                if parts:
                    sequences.append(''.join(parts).upper())
                parts = []
            elif line.strip():
                parts.append(line.strip())
    if parts:
        sequences.append(''.join(parts).upper())
    return dict(bases=sum(map(len, sequences)), contigs=len(sequences),
                windows=sum(max(0, len(m.group())-K+1) for s in sequences
                            for m in re.finditer('[ACGT]+', s)))


def run(command, log):
    command = list(map(str, command))
    with log.open('a') as stream:
        stream.write('\n$ '+shlex.join(command)+'\n')
        stream.flush()
        subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)


def count(source, output, log, presence=False, fastq=False, threads=8, memory=8):
    temporary = output.parent/(output.name+'.tmpdir')
    temporary.mkdir(parents=True, exist_ok=True)
    run([KMC, '-k31', '-ci1', '-cs255' if presence else '-cs1000000000',
         '-cx1000000000', '-fq' if fastq else '-fm', f'-t{threads}', f'-m{memory}',
         '-sm', '-hp', '-j'+str(output)+'.json', source, output, temporary], log)
    stats = json.loads(output.with_suffix(output.suffix+'.json').read_text())['Stats']
    assert stats['#k-mers_below_min_threshold'] == stats['#k-mers_above_max_threshold'] == 0
    return stats


def total_count(database, log):
    command = [str(KMC_TOOLS), '-t4', 'transform', str(database), 'dump', '/dev/stdout']
    total = 0
    with log.open('a') as errors:
        process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=errors, text=True)
        for line in process.stdout:
            total += int(line.split()[1])
        if process.wait():
            raise RuntimeError(f'KMC dump failed: {database}')
    return total


def prepare(args):
    data = json.loads(args.input.read_text())
    rows = []
    for row in data['rows']:
        assert row['status'] in ('COMPLETE', 'NO_DIPLOID_OUTPUT'), row
        files = []
        for name, expected in sorted(row['sequence']['inputs'].items()):
            path = (args.work/name).resolve()
            assert path.is_file() and sha(path) == expected, path
            info = dict(path=str(path.relative_to(args.work)), sha256=expected, **fasta_stats(path))
            files.append(info)
        assert len(files) == 2
        if row['status'] == 'COMPLETE':
            assert all(f['windows'] > 0 for f in files)
        rows.append({**{key:row[key] for key in ('method', 'mode', 'depth', 'status')}, 'files':files})
    truth = []
    for parent, path in (('MATERNAL', args.truth_maternal), ('PATERNAL', args.truth_paternal)):
        assert path.is_file(), f'Missing Q100 chromosome 6 FASTA: {path}'
        digest = sha(path)
        assert digest == TRUTH_SHA256[parent], ('Q100 reference differs', parent, path)
        with path.open() as stream:
            assert stream.readline().split()[0] == '>chr6_'+parent, path
        info = fasta_stats(path)
        assert info['contigs'] == 1 and info['windows'] > 0, path
        truth.append(dict(parent=parent, path=str(path), sha256=digest, **info))
    manifest = dict(k=K, depths=data['depths'], reference_id=REFERENCE_ID,
                    truth_files=truth, rows=rows,
                    binaries={name:sha(path) for name,path in [('kmc',KMC),('kmc_tools',KMC_TOOLS)]})
    target = ROOT/'manifest.json'
    if target.exists():
        assert json.loads(target.read_text()) == manifest, 'QV inputs changed; use a new output directory'
    else:
        save(target, manifest)
    receipt = ROOT/'PREPARED.json'
    if receipt.exists():
        assert json.loads(receipt.read_text())['manifest_sha256'] == sha(target)
        assert all((ROOT/('truth.kmc_'+s)).is_file() for s in ('pre','suf'))
        print('Reusing the validated Q100 k-mer database')
        return
    (ROOT/'truth.list').write_text('\n'.join(t['path'] for t in truth)+'\n')
    log = ROOT/'prepare.commands.log'
    start = time.monotonic()
    counts = count('@'+str(ROOT/'truth.list'), ROOT/'truth', log,
                   presence=True, threads=args.threads, memory=args.memory_gb)
    assert counts['#Total_sequences'] == len(truth)
    assert counts['#Total no. of k-mers'] == sum(t['windows'] for t in truth)
    save(receipt, dict(status='PASS', manifest_sha256=sha(target),
         reference_id=REFERENCE_ID, elapsed_seconds=time.monotonic()-start, truth_count_stats=counts))
    print('Fixed Q100 k-mer database ready', flush=True)


def score(args, depth):
    manifest = json.loads((ROOT/'manifest.json').read_text())
    signature = sha(ROOT/'manifest.json')
    assert json.loads((ROOT/'PREPARED.json').read_text())['manifest_sha256'] == signature
    assert depth in manifest['depths']
    out = ROOT/'depths'/depth
    out.mkdir(parents=True, exist_ok=True)
    log = out/'commands.log'
    results, cache = [], {}
    for row in [r for r in manifest['rows'] if r['depth'] == depth]:
        haps = []
        for info in row['files']:
            key = info['sha256']
            path = args.work/info['path']
            assert sha(path) == key, path
            if key not in cache:
                if not info['windows']:
                    cache[key] = from_counts(0,0)
                else:
                    database, errors = out/key, out/(key+'.errors')
                    count(path, database, log)
                    total = total_count(database, log)
                    assert total == info['windows'], path
                    run([KMC_TOOLS, '-t8', 'simple', database, ROOT/'truth',
                         'kmers_subtract', errors, '-cs1000000000'], log)
                    cache[key] = from_counts(total_count(errors, log), total)
            haps.append({**info, **cache[key]})
        pair = (from_counts(sum(h['error_kmer_occurrences'] for h in haps),
                            sum(h['total_kmer_occurrences'] for h in haps))
                if row['status'] == 'COMPLETE' else None)
        results.append({**{key:row[key] for key in ('method','mode','depth','status')},
                        'haplotypes':haps, 'pair':pair})
        print(row['method'], row['mode'], depth, pair, flush=True)
    save(out/'results.json', dict(k=K, manifest_sha256=signature, rows=results))


def collect(args):
    manifest = json.loads((ROOT/'manifest.json').read_text())
    signature = sha(ROOT/'manifest.json')
    assert json.loads((ROOT/'PREPARED.json').read_text())['manifest_sha256'] == signature
    rows = []
    for depth in manifest['depths']:
        record = json.loads((ROOT/'depths'/depth/'results.json').read_text())
        assert record['k'] == K and record['manifest_sha256'] == signature
        rows.extend(record['rows'])
    data = dict(k=K, reference_id=REFERENCE_ID,
                truth_sha256={t['parent']:t['sha256'] for t in manifest['truth_files']},
                manifest_sha256=signature, rows=rows)
    temporary = args.export.with_suffix('.pending.json')
    save(temporary, data)
    result = verify(temporary, args.input)
    temporary.replace(args.export)
    print(json.dumps(result), args.export)


if __name__ == '__main__':
    work = Path(os.environ.get('WORK','.')).resolve()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('prepare','score','collect','all'))
    parser.add_argument('depth', nargs='?')
    parser.add_argument('--work', type=Path, default=work)
    parser.add_argument('--input', type=Path)
    parser.add_argument('--output-dir', type=Path)
    parser.add_argument('--export', type=Path)
    parser.add_argument('--truth-maternal', type=Path, default=os.environ.get('Q100_MATERNAL'))
    parser.add_argument('--truth-paternal', type=Path, default=os.environ.get('Q100_PATERNAL'))
    parser.add_argument('--kmc', default=os.environ.get('KMC','kmc'))
    parser.add_argument('--kmc-tools', default=os.environ.get('KMC_TOOLS','kmc_tools'))
    parser.add_argument('--threads', type=int, default=int(os.environ.get('THREADS','64')))
    parser.add_argument('--memory-gb', type=int, default=32)
    args = parser.parse_args()
    args.work = args.work.resolve()
    args.input = (args.input or args.work/'results/benchmark.json').resolve()
    args.export = (args.export or args.work/'results/qv.json').resolve()
    ROOT = (args.output_dir or args.work/'qv-q100').resolve()
    args.truth_maternal = (args.truth_maternal or args.work/'evaluation-cache/mat.fa').resolve()
    args.truth_paternal = (args.truth_paternal or args.work/'evaluation-cache/pat.fa').resolve()
    repository = Path(__file__).resolve().parents[4]
    assert not ROOT.is_relative_to(repository) and not args.export.resolve().is_relative_to(repository), 'Keep QV outputs outside the repository'
    ROOT.mkdir(parents=True, exist_ok=True)
    KMC = Path(shutil.which(args.kmc) or args.kmc).resolve()
    KMC_TOOLS = Path(shutil.which(args.kmc_tools) or args.kmc_tools).resolve()
    if args.action in ('prepare','all'):
        prepare(args)
    if args.action == 'score':
        if args.depth is None: parser.error('score requires a depth, such as 8x')
        score(args,args.depth)
    if args.action == 'all':
        for depth in json.loads((ROOT/'manifest.json').read_text())['depths']:
            score(args,depth)
    if args.action in ('collect','all'):
        collect(args)
