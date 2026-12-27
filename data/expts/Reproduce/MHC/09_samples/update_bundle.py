#!/usr/bin/env python3
"""Record HG002's selected MHC short-read sets (select_mhc.py output) in data.zip.

Rewrites 03_reads/membership/SR.tsv.gz and the SR rows of 03_reads/expected_reads.json, so that
preflight.py and 03_reads/extract.py check and rebuild exactly these sets. Hi-C entries are unchanged.
usage: update_bundle.py <select_mhc output for HG002>
"""
import gzip
import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
DEPTHS = ['2x', '4x', '8x', '16x', '32x', 'Total']


def main():
    src = Path(sys.argv[1])
    receipt = json.loads((src/'SR/COMPLETE.json').read_text())
    assert receipt['sample'] == 'HG002' and [d for d in receipt['rows'] if d != '1x'] == DEPTHS, receipt['rows'].keys()
    lines = ['read_id\tfirst_depth_index']
    with open(src/'membership.tsv') as f:
        assert next(f).split('\t')[:2] == ['readID', 'first_depth']
        for line in f:
            name, first = line.split('\t')[:2]
            lines.append(f'{name}\t{DEPTHS.index(first) if first != "1x" else 0}')  # 1x (gene recovery only) is inside 2x
    buffer = io.BytesIO()
    with gzip.GzipFile(filename='', mode='wb', fileobj=buffer, mtime=0) as g:
        g.write(('\n'.join(lines)+'\n').encode())
    membership = buffer.getvalue()
    zpath = HERE/'data.zip'
    with zipfile.ZipFile(zpath) as z:
        entries = [(i, z.read(i.filename)) for i in z.infolist()]
    expected = json.loads(next(d for i, d in entries if i.filename == '03_reads/expected_reads.json'))
    expected['membership_files']['SR.tsv.gz'] = hashlib.sha256(membership).hexdigest()
    keep = ('pairs', 'bases', 'raw_depth', 'R1_sha256_uncompressed', 'R2_sha256_uncompressed')
    expected['rows'] = [r for r in expected['rows'] if r['kind'] != 'SR'] + \
        [dict(kind='SR', depth=d, aligned_depth=receipt['rows'][d]['depth_aligned'],
              **{k: receipt['rows'][d][k] for k in keep}) for d in DEPTHS]
    replaced = {'03_reads/membership/SR.tsv.gz': membership,
                '03_reads/expected_reads.json': (json.dumps(expected, indent=2)+'\n').encode()}
    tmp = zpath.with_suffix('.zip.partial')
    with zipfile.ZipFile(tmp, 'w', zipfile.ZIP_DEFLATED) as z:
        for info, data in entries:
            z.writestr(info, replaced.get(info.filename, data))
    tmp.replace(zpath)
    print('Updated', zpath, 'SR membership', expected['membership_files']['SR.tsv.gz'][:12])


if __name__ == '__main__':
    main()
