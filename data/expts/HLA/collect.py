#!/usr/bin/env python3
"""Score new HLA runs using the archived Q100 truth and the same criteria."""
import argparse,hashlib,json,zipfile
from pathlib import Path
from score import score

def main():
 here=Path(__file__).resolve().parent;p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--work',type=Path,required=True);p.add_argument('--mhc-work',type=Path,required=True);p.add_argument('--cosigt-work',type=Path);a=p.parse_args()
 root=a.work/'evaluation';root.mkdir(parents=True,exist_ok=True)
 if (root/'manifest.json').exists():raise SystemExit('Choose a new evaluation directory; refusing overwrite.')
 with zipfile.ZipFile(here/'hla_data.zip') as z:
  m=json.loads(z.read('manifest.json'));oldruns=m['runs'];m['runs']=[];m['files']={}
  names=[m['group_map']]+[t['gtf'] for t in m['truth']]+[s['file'] for t in m['truth'] for s in t['sequences']]
  for name in names:
   dest=root/name;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(z.read(name));m['files'][name]=hashlib.sha256(dest.read_bytes()).hexdigest()
 def add(source,name):
  source=source.resolve();assert source.exists(),source
  dest=root/name;dest.parent.mkdir(parents=True,exist_ok=True);dest.symlink_to(source)
  m['files'][name]=hashlib.sha256(source.read_bytes()).hexdigest();return name
 for old in oldruns:
  tool,depth=old['tool'],old['depth'];run=a.work/'runs'/tool/depth;prefix=f'runs/{tool}/{depth}'
  if tool=='cosigt':
   c=a.cosigt_work or a.work/'cosigt';run=c/'runs'/depth
  exitfile=run/'exit-code.txt';assert exitfile.exists(),f'Missing run: {tool} {depth}'
  ok=int(exitfile.read_text())==0
  r={'tool':tool,'depth':depth,'format':old['format'],'status':'COMPLETE' if ok else 'FAILED','calls':[],'sequences':[],'resources':[]}
  if tool=='cosigt':
   if ok:
    r['contig_genes']={x['contig']:x['gene'] for x in json.loads((run/'selected.json').read_text())}
    r['calls']=[add(run/'annotation.gtf.gz',prefix+'/annotation.gtf.gz')]
    r['sequences']=[add(run/'selected.fa',prefix+'/selected.fa')]
   r['resources']=[add(c/'alignments'/depth/'resources.txt',prefix+'/alignment.resources.txt')]
   for stage in ['genotyping','extraction','annotation']:
    r['resources'].append(add(run/f'{stage}.resources.txt',prefix+f'/{stage}.resources.txt'))
  elif tool in ['DipGenie-v2','hifiasm']:
   native=a.mhc_work/('runs/SR' if tool=='DipGenie-v2' else 'denovo/runs/HiFi')/depth/tool
   rs=native/('inference.resources.txt' if tool=='DipGenie-v2' else 'assembly.resources.txt')
   r['resources'].append(add(rs,prefix+'/native.resources.txt'))
   for h in [1,2]:
    seq=native/f'hap{h}.fa';r['sequences'].append(add(seq,prefix+f'/hap{h}.fa'))
    if seq.stat().st_size:
     r['calls'].append(add(run/f'hap{h}/annotation.gtf.gz',prefix+f'/hap{h}.gtf.gz'))
     r['resources'].append(add(run/f'hap{h}/resources.txt',prefix+f'/hap{h}.resources.txt'))
    else:r['status']='NO_DIPLOID_OUTPUT'
  else:
   call={'t1k':'output/HG002_genotype.tsv','spechla':'output/HG002/hla.result.txt','fufihla':'output.out'}[tool]
   if ok:r['calls'].append(add(run/call,prefix+'/calls.txt'))
   r['resources'].append(add(run/'resources.txt',prefix+'/native.resources.txt'))
   if tool=='spechla':
    paths=[f for g in m['genes'] for f in (run/'output/HG002').glob('hla.allele.*.'+g.replace('-','_')+'.fasta')]
    if ok:r['native_g_calls']=add(run/'output/HG002/hla.result.g.group.txt',prefix+'/native_g_calls.txt')
   elif tool=='fufihla':paths=[f for g in m['genes'] for f in (run/'output/consensus').glob(g+'_asm*.fa')]
   else:paths=[]
   r['sequences']=[add(f,prefix+'/sequences/'+f.name) for f in paths]
  m['runs'].append(r)
 (root/'manifest.json').write_text(json.dumps(m,indent=2)+'\n')
 result=score(root);out=a.work/'evaluation.json';out.write_text(json.dumps(result,indent=2)+'\n');print(out)
if __name__=='__main__':main()
