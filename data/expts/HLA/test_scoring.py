#!/usr/bin/env python3
"""Regression checks for copy accounting, resolution and complete-gene recovery."""
from score import best_match,fields
assert best_match([{'a'}],['a','a'])==1
assert best_match([{'a'},{'a'}],['a','a'])==2
assert best_match([{'a','b'}],['a','b'])==0
assert best_match([{'a','b'}],['a','b'],True)==1
assert best_match([{None}],[None,None])==0
assert fields('HLA-C*12:03:01:new',3)=='HLA-C*12:03:01'
assert fields('HLA-C*12:03:01:new',4) is None
assert fields('HLA-A*01:01:01G',2) is None
print('PASS: no double counting, unresolved truth/calls, and field/G-group separation.')
# A neighboring gene in a selected locus must not count as an extra prediction.
import tempfile
from pathlib import Path
import score
score.GENES=['A','B']
score.truth_seq={'A':[{'sequence':'ACAA','parent':'MAT'},{'sequence':'GTCT','parent':'PAT'}],
                 'B':[{'sequence':'GGAT','parent':'MAT'},{'sequence':'CCGA','parent':'PAT'}]}
with tempfile.TemporaryDirectory() as tmp:
 p=Path(tmp)/'selected.fa';p.write_text('>A_copy1\nTTGGATTT\n')
 assert score.exact_recovery([p])['correct']==1
 assert score.exact_recovery([p],{'A_copy1':'A'})['correct']==0
print('PASS: locus-specific recovery excludes neighboring genes.')
