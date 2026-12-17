#!/usr/bin/env python3
"""Validate the frozen experimental configuration before inference or assembly."""
import math,os,shutil,sys
from pathlib import Path
import pysam
sys.path.insert(0,str(Path(__file__).resolve().parent/'lib'))
from common import WORK,DEPTHS,read,save,digest,tool,bundled_json

def validate_hifi(hifi):
    expected=bundled_json('provenance/hifi_depths.json')
    assert hifi['status']=='PASS' and hifi['accession']==expected['accession']=='SRR34290934'
    assert hifi['nested'] and hifi['seed']==expected['seed']==42
    rows={row['depth']:row for row in hifi['rows']}
    assert len(rows)==len(hifi['rows'])==len(DEPTHS) and set(rows)==set(DEPTHS)
    inputs={}
    for fixed in expected['rows']:
        row=rows[fixed['depth']]
        for key in ('reads','bases','sha256'):
            assert row[key]==fixed[key], ('HiFi subset differs from the measured input',fixed['depth'],key)
        assert math.isclose(row['actual_depth'],fixed['actual_depth'],rel_tol=0,abs_tol=1e-12)
        value=digest(row['path'])
        assert value==fixed['sha256'], ('HiFi FASTQ differs from the measured input',row['path'])
        inputs[row['path']]=value
    return inputs

def main():
    L=4920303
    expectations={H:(L-1)*(H-1)/H*(-math.expm1(-4*5000*4.6e-9/H)) for H in (51,109)}
    assert int(os.environ['R_V1'])==2*math.ceil(expectations[109])==10
    assert int(os.environ['R_V2'])==2*math.ceil(expectations[51])==18
    assert int(os.environ['TOP_H'])==51 and int(os.environ['THREADS'])==64
    panel=read(WORK/'panel/manifest.json')
    assert panel['reference_haplotypes']==108 and not panel['HG002_in_panel']
    graph=read(WORK/'graphs/sequence-validation.json')
    assert graph['paths']==109 and graph['all_path_sequences_identical'] and not graph['HG002_in_panel']
    dag=read(WORK/'graphs/v1-index/COMPLETE.json')
    assert dag['paths']==109 and dag['acyclic'] and dag['all_VCF_haplotype_sequences_exact']
    inputs={}
    for row in bundled_json('03_reads/expected_reads.json')['rows']:
        for mate in (1,2):
            p=WORK/'reads'/row['kind']/row['depth']/f'R{mate}.fastq'
            value=digest(p);assert value==row[f'R{mate}_sha256_uncompressed'],str(p)
            inputs[str(p)]=value
    hifi=read(WORK/'reads/HiFi-SRR34290934/COMPLETE.json')
    inputs.update(validate_hifi(hifi))
    for kind in ('smvar','stvar'):
        for line in (WORK/'truth'/(kind+'.bed')).read_text().splitlines():
            c,a,b=line.split()[:3];assert c=='chr6' and 28381554<=int(a)<int(b)<=33301857
        with pysam.VariantFile(str(WORK/'truth'/(kind+'.vcf.gz'))) as f:
            assert list(f.header.samples)==['HG002']
    binaries={}
    for name in ('DIPGENIE','DIPGENIE_V1','HIFIASM'):
        path=Path(os.environ[name]).resolve();assert os.access(path,os.X_OK)
        binaries[name]=dict(path=str(path),sha256=digest(path))
    for name in ('BCFTOOLS','SAMTOOLS','BWA_MEM2','VG','KMC','KMC_TOOLS','MINIMAP2','RTG','TRUVARI'):
        assert shutil.which(tool(name)), ('Required executable not found',name,tool(name))
    for name in ('hap.py','mafft','java','rg','/usr/bin/time'):
        assert shutil.which(name), ('Required command not found on PATH',name)
    save(WORK/'PREFLIGHT.json',dict(status='PASS',graph_paths=109,L=L,
        methods={'DipGenie-v1':dict(R=10,retained_paths=109),
                 'DipGenie-v2':dict(R=18,retained_paths=51,top_h=51)},
        expected_per_haplotype=expectations,mu_Morgans_per_bp=4.6e-9,Ne=5000,
        inputs=inputs,binaries=binaries,threads=64))
    print('PASS: v1 uses 109 paths/R=10; v2 uses 51 paths/R=18; reads, truth and binaries verified')

if __name__=='__main__':main()
