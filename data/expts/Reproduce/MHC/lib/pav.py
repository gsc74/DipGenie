"""Unmodified PAV 2.4.6 assembly-to-VCF workflow."""
import os
from pathlib import Path
from common import WORK, read, save, digest, run

MERGE='nr::exact:match'

def call_pav(dest):
    target=dest/'pav';target.mkdir(exist_ok=True)
    query=target/'HG002.vcf.gz'
    inputs={str(dest/f'hap{i}.fa'):digest(dest/f'hap{i}.fa') for i in (1,2)}
    if (target/'CALLED.json').exists():
        receipt=read(target/'CALLED.json')
        assert receipt['inputs']==inputs and receipt['query_sha256']==digest(query) and receipt.get('merge')==MERGE
        return query
    # Merge SVs/indels across the two haplotypes only when breakpoints and sequence are identical. PAV's default
    # (nr::ro(0.5):szro(0.5,200,2):match) collapses similar but different alleles into one homozygous record that
    # keeps one haplotype's allele, which makes the evaluation depend on the order of hap1 and hap2.
    save(target/'config.json',dict(reference=str(WORK/'reference/CHM13v2.fa.gz'),
         merge_ins=MERGE,merge_del=MERGE,merge_inv=MERGE))
    (target/'assemblies.tsv').write_text('NAME\tHAP_h1\tHAP_h2\nHG002\t'+str(dest/'hap1.fa')+'\t'+str(dest/'hap2.fa')+'\n')
    env=os.environ.copy()
    python=Path(env['PAV_PYTHON']).resolve()
    env['PATH']=str(python.parent)+':'+env['PATH']
    env.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONNOUSERSITE='1')
    env.pop('PYTHONPATH',None)
    run([python,'-m','snakemake','-s',Path(env['PAV_HOME']).resolve()/'Snakefile',
         '--cores',env.get('PAV_CORES','48'),'--rerun-incomplete','--notemp',
         '--restart-times','2','--keep-going','--printshellcmds','--latency-wait','60',
         'HG002.vcf.gz'],target/'pav.log',cwd=target,env=env)
    save(target/'CALLED.json',dict(status='PASS',inputs=inputs,query_sha256=digest(query),
         version='PAV 2.4.6',merge=MERGE,source_revision='88df4dbfa59846b62e2d240b052b069a359ac22e'))
    return query
