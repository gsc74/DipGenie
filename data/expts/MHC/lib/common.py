"""Paths, immutable input receipts and command logging for the MHC experiment."""
import gzip
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import time
from zipfile import ZipFile

HERE = Path(__file__).resolve().parents[1]
WORK = Path(os.environ.get('WORK', '.')).resolve()
REPO = HERE.parents[2]
THREADS = int(os.environ.get('THREADS', '64'))
SAMPLE = 'HG002'
DEPTHS = ('2x', '4x', '8x', '16x', '32x', 'Total')
START, END = 28381554, 33301857
LENGTH = END - START


def tool(name, default=None):
    return os.environ.get(name, default or name.lower())


def read(path):
    return json.loads(Path(path).read_text())


def bundled_bytes(name):
    with ZipFile(HERE/'data.zip') as archive:
        return archive.read(name)


def bundled_json(name):
    return json.loads(bundled_bytes(name))


def save(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')


def digest(path, algorithm='sha256', decompress=False):
    h = hashlib.new(algorithm)
    opener = gzip.open if decompress and str(path).endswith('.gz') else open
    with opener(path, 'rb') as stream:
        for chunk in iter(lambda: stream.read(8 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def run(argv, log, cwd=None, env=None, stdout=None):
    log = Path(log)
    log.parent.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    with log.open('a') as stream:
        stream.write('$ '+shlex.join(map(str, argv))+'\n'); stream.flush()
        subprocess.run(list(map(str, argv)), check=True, cwd=cwd, env=env,
                       stdout=stdout if stdout is not None else stream, stderr=stream)
    return time.monotonic()-start


def shell(command, log):
    return run(['bash', '-Eeuo', 'pipefail', '-c', command], log)


def complete(dest, inputs):
    path = Path(dest)/'COMPLETE.json'
    if not path.exists():
        return False
    result = read(path)
    if result.get('inputs') != {str(p): digest(p) for p in inputs}:
        raise ValueError(f'Inputs differ from completed run: {dest}')
    for path, expected in result.get('outputs', {}).items():
        if digest(path) != expected:
            raise ValueError(f'Completed output changed: {path}')
    return True


def finish(dest, inputs, outputs, **details):
    save(Path(dest)/'COMPLETE.json', dict(status='PASS',
         inputs={str(p):digest(p) for p in inputs},
         outputs={str(p):digest(p) for p in outputs}, **details))


def fasta(path):
    import pysam
    with pysam.FastxFile(str(path)) as stream:
        for record in stream:
            yield record.name, record.sequence.upper()


def paired_paths(kind, depth):
    return tuple(WORK/'reads'/kind/depth/f'R{i}.fastq' for i in (1, 2))


def reference():
    return WORK/'reference/CHM13v2.fa'
