#!/usr/bin/env python3
"""Regenerate the MHC figures from data.zip without running experiments."""
import argparse
from pathlib import Path
import tempfile
from zipfile import ZipFile

from plot import plot
from report import generate
from verify import verify


def redraw(archive, output, blog):
    with tempfile.TemporaryDirectory(prefix='mhc-report-') as directory:
        directory = Path(directory)
        with ZipFile(archive) as bundled:
            for name in ('benchmark.json', 'runtime.json', 'qv.json', 'genes.json'):
                (directory/name).write_bytes(bundled.read('results/'+name))
        benchmark, runtime, qv, genes = (directory/name for name in ('benchmark.json', 'runtime.json', 'qv.json', 'genes.json'))
        verify(benchmark)
        plot(benchmark, runtime, qv, genes, output)
        generate(benchmark, blog, qv, genes)


if __name__ == '__main__':
    scripts = Path(__file__).resolve().parents[1]
    docs = scripts.parents[1]/'docs'
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, default=scripts/'data.zip')
    parser.add_argument('--output-dir', type=Path, default=docs/'figures')
    parser.add_argument('--blog', type=Path, default=docs/'mhc_perf.md')
    args = parser.parse_args()
    redraw(args.archive, args.output_dir, args.blog)
