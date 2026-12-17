"""Variant accuracy and sequence metrics for the two native assembly outputs."""
import fcntl,os,subprocess
from pathlib import Path
from common import WORK,tool,run,read,save,digest
from phase import prepare_cache,CACHE
from pav import call_pav
from sequence_metrics import score
from experiment import evaluate_variants
from outcomes import pav_no_alignments

def prepare_merqury():
    prepare_cache()
    dest=WORK/'evaluation-cache/merqury';dest.mkdir(parents=True,exist_ok=True)
    binary=Path(os.environ['MERYL_DIR'])/'meryl'
    with (dest/'build.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if (dest/'COMPLETE.json').exists():return
        for parent in ('mat','pat'):
            run([binary,'k=31','threads=32','memory=32','count',CACHE/(parent+'.fa'),
                 'output',dest/(parent+'.all.meryl')],dest/'build.log')
        for a,b in [('mat','pat'),('pat','mat')]:
            run([binary,'threads=32','memory=32','difference','output',dest/(a+'.only.meryl'),
                 dest/(a+'.all.meryl'),dest/(b+'.all.meryl')],dest/'build.log')
        save(dest/'COMPLETE.json',dict(status='PASS',Q100='v1.1 chr6',k=31,
             sources={p:digest(CACHE/(p+'.fa')) for p in ('mat','pat')},
             rule='Canonical k-mers present in one haplotype and absent from the other; evaluation only'))

def evaluate(dest):
    prepare_merqury()
    receipt=read(dest/'ASSEMBLED.json')
    result=score(dest/'hap1.fa',dest/'hap2.fa',dest/'sequence-evaluation',
                 global_orientation=dest.name!='Platanus-allee')
    metrics=dict(sequence=result)
    if all(receipt['haplotype_records']):
        try:
            query=call_pav(dest)
        except subprocess.CalledProcessError:
            outcome=pav_no_alignments(dest)
            if outcome is None:raise
            metrics.update(SNP_F1=None,SV_F1=None,**outcome)
        else:
            metrics.update(evaluate_variants(query,dest),query_sha256=digest(query))
    else:metrics.update(SNP_F1=None,SV_F1=None,status='NO_DIPLOID_OUTPUT')
    save(dest/'metrics.json',metrics)
    save(dest/'COMPLETE.json',dict(status=metrics.get('status','PASS'),metrics_sha256=digest(dest/'metrics.json')))
    return metrics
