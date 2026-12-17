"""Sequence inputs for common contiguity and hap-mer evaluation."""
from pathlib import Path
from common import WORK,START,END,tool,run,read,save,digest
from sequence_metrics import score

def evaluate_inference(method,mode,dest,query):
    from assembly_evaluation import prepare_merqury
    prepare_merqury()
    if method=='DipGenie-v2' or (method=='DipGenie-v1' and mode=='SR'):
        result=score(dest/'hap1.fa',dest/'hap2.fa',dest/'sequence-evaluation')
    else:
        out=dest/'VCF-consensus';out.mkdir(exist_ok=True)
        inputs=dict(query_sha256=digest(query),interval=['chr6',START,END])
        if (out/'COMPLETE.json').exists():assert read(out/'COMPLETE.json')==inputs
        else:
            with (out/'reference.fa').open('w') as stream:
                run([tool('SAMTOOLS'),'faidx',WORK/'reference/CHM13v2.fa',f'chr6:{START+1}-{END}'],
                    out/'reference.log',stdout=stream)
            for hap in (1,2):
                with (out/f'hap{hap}.fa').open('w') as stream:
                    run([tool('BCFTOOLS'),'consensus','-s','HG002','-H',hap,'-f',out/'reference.fa',query],
                        out/f'hap{hap}.log',stdout=stream)
            save(out/'COMPLETE.json',inputs)
        result=score(out/'hap1.fa',out/'hap2.fa',out/'sequence-evaluation')
        result['input_type']='VCF-derived haplotype consensus; sequence N50 is not a de novo assembly statistic'
    save(dest/'sequence-metrics.json',result)
    return result
