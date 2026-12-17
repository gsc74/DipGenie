#!/usr/bin/env python3
"""Update data.zip from supporting data or results kept outside the repository."""
import argparse
from pathlib import Path, PurePosixPath
import tempfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED


def package(source, archive, prefix=''):
    prefix = PurePosixPath(prefix)
    if prefix.is_absolute() or '..' in prefix.parts:
        raise ValueError('Archive prefix must be a relative path')
    entries = {}
    if archive.exists():
        with ZipFile(archive) as previous:
            entries = {name: previous.read(name) for name in previous.namelist()}
    additions = 0
    for path in sorted(source.rglob('*')):
        if path.is_file() and (path.suffix in ('.json', '.csv', '.tsv', '.gz')
                               or path.name == 'summary.md'
                               or path.name.endswith('.resources.txt')):
            name = str(prefix / path.relative_to(source).as_posix())
            entries[name] = path.read_bytes()
            additions += 1
    if not additions:
        raise ValueError(f'No supporting data found in {source}')
    archive.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=archive.parent, suffix='.zip.tmp', delete=False) as stream:
        temporary = Path(stream.name)
    try:
        with ZipFile(temporary, 'w', compression=ZIP_DEFLATED, compresslevel=9) as output:
            for name, value in sorted(entries.items()):
                info = ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
                info.compress_type = ZIP_DEFLATED
                info.external_attr = 0o100644 << 16
                output.writestr(info, value)
        with ZipFile(temporary) as check:
            assert check.testzip() is None
            assert all(check.read(name) == value for name, value in entries.items())
        temporary.replace(archive)
    finally:
        temporary.unlink(missing_ok=True)
    print(f'Packed {len(entries)} supporting files in {archive}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir', type=Path, required=True)
    parser.add_argument('--archive', type=Path, default=Path(__file__).resolve().parent / 'data.zip')
    parser.add_argument('--prefix', default='')
    args = parser.parse_args()
    package(args.source_dir, args.archive, args.prefix)
