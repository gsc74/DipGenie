"""Q100 parental marker databases for Merqury phase blocks."""
import fcntl,os
from pathlib import Path
from common import WORK,run,save,digest
from phase import prepare_cache,CACHE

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
