#!/usr/bin/env python3
"""Truth-guided rephasing (diagnostic), as for chromosome 1: the run's phased calls keep their
genotypes, heterozygous calls matching a truth heterozygote take the truth phase
(oracle_phase.py), and switch and Hamming error rates are scored with the same masked yak
evaluation as the actual calls. Writes <run>/phasing/phasing.tsv (actual and roofline rows).

usage: rephase.py SR|mixed <depth> DipGenie-v2|VG
"""
import fcntl,subprocess,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lib'))
from common import WORK,tool,run,read,digest
from phase import score_phase

mode,depth,method=sys.argv[1:4]
dest=WORK/'runs'/mode/depth/method
query=dest/'HapCUT2/calls.vcf.gz' if method=='VG' else dest/'pav/HG002.vcf.gz'
assert query.exists(),query
# Skip only if the stored result was computed from the current calls; rerunning would rewrite the dated roofline VCF.
done=dest/'phasing/actual/metrics.json'
if (dest/'phasing/phasing.tsv').exists() and done.exists() and read(done)['query_sha256']==digest(query):
    sys.exit(0)
bcftools=tool('BCFTOOLS');ref=WORK/'reference/CHM13v2.fa'
cache=WORK/'evaluation-cache/oracle';cache.mkdir(parents=True,exist_ok=True)
truth=cache/'truth.norm.vcf.gz'
with (cache/'build.lock').open('a') as lock:
    fcntl.flock(lock,fcntl.LOCK_EX)
    if not (cache/'COMPLETE').exists():
        subprocess.run(f"{bcftools} concat -a {WORK}/truth/smvar.vcf.gz {WORK}/truth/stvar.vcf.gz -Ou | "
                       f"{bcftools} norm -f {ref} -m -any -Ou | {bcftools} view -i 'GT!=\"mis\"' -Ou | "
                       f"{bcftools} sort -Oz -o {truth}",shell=True,check=True)
        run([bcftools,'index','-f','-t',truth],cache/'build.log')
        (cache/'COMPLETE').touch()
out=dest/'phasing';out.mkdir(exist_ok=True)
norm=out/'calls.norm.vcf.gz'
subprocess.run(f"{bcftools} norm -f {ref} -m -any {query} -Ou | {bcftools} view -i 'GT!=\"mis\"' -Ou | "
               f"{bcftools} sort -Oz -o {norm}",shell=True,check=True)
run([bcftools,'index','-f','-t',norm],out/'rephase.log')
with (out/'roofline.log').open('w') as log:
    subprocess.run([sys.executable,Path(__file__).with_name('oracle_phase.py'),truth,norm,out/'roofline.vcf'],
                   stderr=log,check=True)
run([bcftools,'view','-Oz','-o',out/'roofline.vcf.gz',out/'roofline.vcf'],out/'rephase.log');(out/'roofline.vcf').unlink()
run([bcftools,'index','-f','-t',out/'roofline.vcf.gz'],out/'rephase.log')
rows={'actual':score_phase(query,out/'actual'),'roofline':score_phase(out/'roofline.vcf.gz',out/'roofline')}
with (out/'phasing.tsv').open('w') as f:
    for kind,m in rows.items():
        for name,key in (('switch','SER'),('hamming','Hamming')):
            v=m[key]['percent'];f.write(f"{kind}\t{name}\t{'NA' if v is None else f'{v:.4f}'}\n")
print((out/'phasing.tsv').read_text(),end='')
