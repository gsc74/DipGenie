#!/usr/bin/env python3
"""Collect a reproducibility run into the common results schema."""
import os
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK,DEPTHS,read,save,digest
from outcomes import pav_no_alignments, normalize_sv_f1, audit_snp_denominator
from phasing_metrics import hamming_error

def record(method,mode,depth,dest):
    row=dict(method=method,mode=mode,depth=depth,status='PENDING')
    if method=='DipGenie-v2' and (dest/'INFERRED.json').exists():
        receipt=read(dest/'INFERRED.json')
        row.update(R=receipt['R'],panel_paths=receipt['retained_paths'])
    path=dest/'metrics.json'
    if path.exists() and (dest/'COMPLETE.json').exists():
        row.update(status='COMPLETE',metrics=normalize_sv_f1(read(path)),source=str(path.relative_to(WORK)),source_sha256=digest(path))
        audit_snp_denominator(row['metrics'],dest/'evaluation')
        if row['metrics'].get('status') not in (None,'PASS'):
            row['status']=row['metrics']['status']
    sequence=dest/'sequence-metrics.json'
    if not sequence.exists():sequence=dest/'sequence-evaluation/metrics.json'
    if sequence.exists():
        row['sequence']=read(sequence)
        row['sequence']['Hamming']=hamming_error(row['sequence'])
        if row['sequence'].get('phase_status')=='NO_DISTINGUISHABLE_DIPLOID_PAIR':
            row['phase_not_evaluable']='The returned sequences do not distinguish two haplotypes'
    if row['status']=='PENDING':
        failed=dest/'FAILED.json'
        if failed.exists():row.update(status='FAILED',error=read(failed))
        outcome=pav_no_alignments(dest)
        if outcome:row.update(status=outcome['status'],caller_outcome=outcome)
    return row

rows=[]
for depth in DEPTHS:
    for method in ('DipGenie-v2','VG'):
        for mode in ('SR','mixed'):
            rows.append(record(method,mode,depth,WORK/'runs'/mode/depth/method))
save(WORK/'results/benchmark.json',dict(graph_paths=109,
    method_parameters={'DipGenie-v2':dict(R=int(os.environ.get('R_V2','18')),retained_paths=int(os.environ.get('TOP_H','101')),
                                          top_h=int(os.environ.get('TOP_H','101')))},
    depths=list(DEPTHS),rows=rows))
print(WORK/'results/benchmark.json')
