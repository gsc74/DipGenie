#!/usr/bin/env python3
"""Check existing regional inputs; never download or extract whole-genome reads."""
import argparse,gzip,hashlib,json,re,zipfile
from pathlib import Path

def fingerprint(path):
 h=hashlib.sha256();count=0
 op=gzip.open if path.suffix=='.gz' else open
 with op(path,'rt') as f:
  while True:
   header=f.readline()
   if not header:break
   seq,plus,qual=f.readline().strip(),f.readline(),f.readline().strip()
   assert header.startswith('@') and plus.startswith('+') and len(seq)==len(qual),path
   name=re.sub(r'/[12]$','',header[1:].split()[0])
   h.update((name+'\t'+seq.upper()+'\t'+qual+'\n').encode());count+=1
 return {'sha256':h.hexdigest(),'reads':count}

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--mhc-work',type=Path,required=True);a=p.parse_args()
 with zipfile.ZipFile(Path(__file__).with_name('hla_data.zip')) as z:m=json.loads(z.read('inputs.json'))
 for row in m:
  dep=row['depth']
  for end in [1,2]:
   path=a.mhc_work/f'reads/SR/{dep}/R{end}.fastq'
   assert fingerprint(path)==row['Illumina'][end-1],path
  path=a.mhc_work/f'reads/HiFi-SRR34290934/{dep}/HG002.fastq.gz'
  assert fingerprint(path)==row['HiFi'],path
  for tool,prefix in [('DipGenie-v2','runs/SR'),('hifiasm','denovo/runs/HiFi')]:
   for hap in [1,2]:assert (a.mhc_work/prefix/dep/tool/f'hap{hap}.fa').exists()
 print('PASS: all six regional read subsets match the archived record fingerprints; reconstruction outputs exist.')
if __name__=='__main__':main()
