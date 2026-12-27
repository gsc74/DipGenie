#!/usr/bin/env python3
"""Validate inputs and settings before the DipGenie v2.1 and VG runs."""
import math,os,shutil,sys
from pathlib import Path
import pysam
sys.path.insert(0,str(Path(__file__).resolve().parent/'lib'))
from common import WORK,DEPTHS,read,save,digest,tool,bundled_json

def main():
    L=4920303
    NE=float(os.environ.get('NE','9809'))
    top=int(os.environ['TOP_H'])
    v21=(L-1)*(top-1)/top*(-math.expm1(-4*NE*4.6e-9/top))
    assert int(os.environ['R_V2'])==2*math.floor(v21+0.5)
    assert int(os.environ['THREADS'])==64
    panel=read(WORK/'panel/manifest.json')
    assert panel['reference_haplotypes']==108 and not panel['HG002_in_panel']
    graph=read(WORK/'graphs/sequence-validation.json')
    assert graph['paths']==109 and graph['all_path_sequences_identical'] and not graph['HG002_in_panel']
    inputs={}
    for row in bundled_json('03_reads/expected_reads.json')['rows']:
        for mate in (1,2):
            p=WORK/'reads'/row['kind']/row['depth']/f'R{mate}.fastq'
            value=digest(p);assert value==row[f'R{mate}_sha256_uncompressed'],str(p)
            inputs[str(p)]=value
    for kind in ('smvar','stvar'):
        for line in (WORK/'truth'/(kind+'.bed')).read_text().splitlines():
            c,a,b=line.split()[:3];assert c=='chr6' and 28381554<=int(a)<int(b)<=33301857
        with pysam.VariantFile(str(WORK/'truth'/(kind+'.vcf.gz'))) as f:
            assert list(f.header.samples)==['HG002']
    binaries={}
    for name in ('DIPGENIE',):
        path=Path(os.environ[name]).resolve();assert os.access(path,os.X_OK)
        binaries[name]=dict(path=str(path),sha256=digest(path))
    for name in ('BCFTOOLS','SAMTOOLS','BWA_MEM2','VG','KMC','MINIMAP2','RTG','TRUVARI'):
        assert shutil.which(tool(name)), ('Required executable not found',name,tool(name))
    for name in ('hap.py','mafft','java','rg','/usr/bin/time'):
        assert shutil.which(name), ('Required command not found on PATH',name)
    save(WORK/'PREFLIGHT.json',dict(status='PASS',graph_paths=109,L=L,
        methods={'DipGenie-v2':dict(R=int(os.environ['R_V2']),retained_paths=top,top_h=top)},
        mu_Morgans_per_bp=4.6e-9,Ne=NE,
        inputs=inputs,binaries=binaries,threads=64))
    print(f"PASS: v2 uses {top} paths/R={os.environ['R_V2']}; reads, truth and binaries verified")

if __name__=='__main__':main()
