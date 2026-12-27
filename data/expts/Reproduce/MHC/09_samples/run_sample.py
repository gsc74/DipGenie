#!/usr/bin/env python3
"""DipGenie v2.1 and VG on one sample's nested MHC short-read sets, for gene recovery.

Same commands, graph and parameters as the HG002 runs (lib/experiment.py), with short reads only and the
sample's own name. Writes $WORK/samples/<sample>/runs/SR/<depth>/<method>/{hap1,hap2}.fa and
$WORK/samples/<sample>/benchmark.json in the format read by 06_evaluation/genes.py.
usage: run_sample.py <sample> <reads_dir>     (reads_dir: output of select_mhc.py, with SR/<depth>/R{1,2}.fastq)
"""
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK, THREADS, tool, run, digest, save  # noqa: E402

TOP_H = int(os.environ.get('TOP_H', '101'))
R = int(os.environ['R_V2'])


def timed(label, argv, dest):
    run(['/usr/bin/time', '-v', '-o', dest/(label+'.resources.txt'), *argv], dest/(label+'.log'))


def split(source, dest, sample):
    with pysam.FastxFile(str(source)) as f:
        rows = [(r.name, r.sequence) for r in f]
    assert len(rows) == 2 and all(len(s) > 1_000_000 for _, s in rows), [(n, len(s)) for n, s in rows]
    for i, (_, seq) in enumerate(rows, 1):
        (dest/f'hap{i}.fa').write_text(f'>{sample}_hap{i}\n{seq}\n')


def infer(sample, method, r1, r2, dest):
    if (dest/'COMPLETE.json').exists():
        return
    dest.mkdir(parents=True, exist_ok=True)
    if method == 'DipGenie-v2':
        timed('inference', [os.environ['DIPGENIE'], '--gindex', WORK/'graphs/dipgenie-index/graph.gindex',
                            '--sr', '-r1', r1, '-r2', r2, '-t', str(THREADS), '-R', str(R), '--top-h', str(TOP_H),
                            '--sample', sample, '--out', dest/'inference'], dest)
        shutil.copy2(dest/'inference/all-components.fa', dest/'haplotypes.fa')
    else:
        vg = os.environ['VG']
        (dest/'kmc').mkdir(exist_ok=True)
        (dest/'reads.list').write_text(f'{r1}\n{r2}\n')
        timed('counting', [tool('KMC'), '-k29', '-m16', '-okff', f'-t{THREADS}', '-hp', '@'+str(dest/'reads.list'),
                           dest/'kmc/sample', dest/'kmc'], dest)
        timed('inference', [vg, 'haplotypes', '--diploid-sampling', '-v2', f'-t{THREADS}',
                            '-i', WORK/'graphs/vg-index/panel.hapl', '-k', dest/'kmc/sample.kff',
                            '-g', dest/'sample.gbz', WORK/'graphs/vg-index/panel.gbz'], dest)
        with (dest/'haplotypes.fa').open('w') as out:
            subprocess.run([vg, 'paths', '-x', str(dest/'sample.gbz'), '-F', '-S', 'recombination'], stdout=out, check=True)
        shutil.rmtree(dest/'kmc')
    split(dest/'haplotypes.fa', dest, sample)
    save(dest/'COMPLETE.json', dict(method=method, sample=sample, R=R if method == 'DipGenie-v2' else None,
                                     top_h=TOP_H if method == 'DipGenie-v2' else None,
                                     reads={str(p): digest(p) for p in (r1, r2)}))


def main():
    sample, reads = sys.argv[1], Path(sys.argv[2]).resolve()
    receipt = json.loads((reads/'SR/COMPLETE.json').read_text())
    depths = list(receipt['rows'])
    base = WORK/'samples'/sample
    rows = []
    for depth in depths:
        r1, r2 = reads/'SR'/depth/'R1.fastq', reads/'SR'/depth/'R2.fastq'
        for method in ('DipGenie-v2', 'VG'):
            dest = base/'runs/SR'/depth/method
            infer(sample, method, r1, r2, dest)
            inputs = {str((dest/f'hap{i}.fa').relative_to(WORK)): digest(dest/f'hap{i}.fa') for i in (1, 2)}
            rows.append(dict(method=method, mode='SR', depth=depth, status='COMPLETE', sequence=dict(inputs=inputs)))
    save(base/'benchmark.json', dict(sample=sample, depths=depths, reads=receipt, rows=rows))
    print(f'{sample}: {len(rows)} runs')


if __name__ == '__main__':
    main()
