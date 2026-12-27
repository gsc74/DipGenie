#!/usr/bin/env python3
"""Copy the pinned COSIGT workflow and let kfilt accept an empty set of unmapped reads.

Our read sets contain only pairs with both mates aligned inside the MHC, so no read is unmapped and kfilt
exits with an error on the empty input; an empty input now gives an empty output. Nothing else changes.
usage: cosigt_workflow.py <pinned cosigt_smk/workflow> <copy>
"""
import shutil, sys
from pathlib import Path
src, dst = Path(sys.argv[1]), Path(sys.argv[2])
if dst.exists():
    shutil.rmtree(dst)
shutil.copytree(src, dst, symlinks=True)
rule = dst/'rules/kfilt.smk'
s = rule.read_text()
start = s.index('rule kfilt_filter_unmapped:')
old = "\t\t'''\n\t\tkfilt \\\n\t\t\tfilter \\\n\t\t\t-I {input.sample} \\"
i = s.index(old, start)
end = s.index("\t\t'''", i+len(old))
body = s[i+len("\t\t'''\n"):end].rstrip('\n')
s = (s[:i]+"\t\t'''\n\t\tif [ \"$(zcat {input.sample} | head -c 1 | wc -c)\" -eq 0 ]; then\n\t\t\tprintf '' | gzip > {output}\n"
     "\t\telse\n"+body+"\n\t\tfi\n"+s[end:])
rule.write_text(s)
print('Patched', rule)
