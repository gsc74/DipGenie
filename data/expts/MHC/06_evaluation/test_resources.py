#!/usr/bin/env python3
"""Check resource-log parsing and aggregation without running inference."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from collect_runtime import collect, parse_time


def log(elapsed='0:02.50', rss=1048576, status=0):
    return (f'Elapsed (wall clock) time (h:mm:ss or m:ss): {elapsed}\n'
            f'Maximum resident set size (kbytes): {rss}\n'
            f'Exit status: {status}\n')


class ResourceTests(unittest.TestCase):
    def test_time_formats_and_rss_units(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root/'inference.resources.txt'
            for elapsed, seconds in [('0:02.50', 2.5), ('1:09:28', 4168)]:
                path.write_text(log(elapsed, rss=1572864))
                result = parse_time(path, root, 'inference')
                self.assertEqual(result['elapsed_seconds'], seconds)
                self.assertEqual(result['peak_rss_kib'], 1572864)

    def test_missing_invalid_or_unsuccessful_measurements_fail(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            path = root/'inference.resources.txt'
            invalid = [log(rss=0), log(status=1), log(elapsed='0:00.00'),
                       log().replace('Maximum resident set size', 'Missing field'),
                       log().replace('Elapsed (wall clock) time', 'Missing field')]
            for text in invalid:
                path.write_text(text)
                with self.assertRaises(ValueError):
                    parse_time(path, root, 'inference')

    def test_sequential_peak_is_maximum_and_hic_reuses_sr(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            dest = root/'runs/SR/2x/VG'
            dest.mkdir(parents=True)
            (dest/'counting.resources.txt').write_text(log('0:02.50', 1572864))
            (dest/'inference.resources.txt').write_text(log('0:04.00', 524288))
            benchmark = root/'benchmark.json'
            benchmark.write_text(json.dumps(dict(depths=['2x'], rows=[
                dict(method='VG', mode=mode, depth='2x', status='COMPLETE')
                for mode in ('SR', 'mixed')])))
            output = root/'results/runtime.json'
            collect(root, benchmark, output, 'reproduction')
            rows = json.loads(output.read_text())['rows']
            for row in rows:
                self.assertEqual(row['elapsed_seconds'], 6.5)
                self.assertEqual(row['peak_rss_gib'], 1.5)
                self.assertEqual(row['peak_rss_kib'], 1572864)
                for component in row['components']:
                    raw = (output.parent/component['archived_source']).read_bytes()
                    self.assertEqual(raw, (root/component['source']).read_bytes())
                    self.assertEqual(hashlib.sha256(raw).hexdigest(), component['source_sha256'])
            self.assertEqual(rows[1]['reused_from_mode'], 'SR')
            self.assertEqual(rows[0]['components'], rows[1]['components'])


if __name__ == '__main__':
    unittest.main()
