#!/usr/bin/env python3
"""Score six HLA genes using native calls and complete Q100 gene sequences."""
import argparse,csv,gzip,hashlib,itertools,json,re
from pathlib import Path
GENES=[]
GROUPS={}
truth={}
truth_seq={}

def load_fasta(p):
 records={};key=None
 if not p.exists() or not p.stat().st_size:return records
 op=gzip.open if p.suffix=='.gz' else open
 with op(p,'rt') as f:
  for l in f:
   if l.startswith('>'):key=l[1:].split()[0];records[key]=[]
   elif key:records[key].append(l.strip().upper())
 return {k:''.join(v) for k,v in records.items()}

def norm(a):
 a=a.strip().lstrip('@')
 return a if a.startswith('HLA-') else 'HLA-'+a

def fields(a,n):
 a=norm(a)
 if a.endswith('G') or '*' not in a:return None
 gene,tail=a.split('*',1);f=tail.split(':')
 if len(f)<n:return None
 vals=[]
 for v in f[:n]:
  x=re.fullmatch(r'(\d+)([NLSCAQ]?)',v)
  if not x:return None
  vals.append(x.group(1))
 # Numeric field accuracy; expression-status suffixes are recorded, not evaluated.
 return gene+'*'+':'.join(vals)

def load_groups(p):
 mapping={}
 for l in p.read_text().splitlines():
  if not l or l.startswith('#'):continue
  gene,alleles,group=l.split(';')[:3]
  for a in alleles.split('/'):
   mapping['HLA-'+gene+a]='HLA-'+gene+(group or a)
 return mapping

def as_group(a):
 a=norm(a)
 if ':new' in a:a=a.split(':new',1)[0]
 if a.endswith('G'):return {a}
 if a in GROUPS:return {GROUPS[a]}
 # Partial allele names cannot be assigned the group of an arbitrary descendant.
 matches={g for name,g in GROUPS.items() if name.startswith(a+':')}
 return matches or {None}

def values(alts,res):
 vals=set()
 for a in alts:
  vals.update(as_group(a) if res=='G' else {fields(a,int(res))})
 return vals

def best_match(predictions,truth,compatible=False):
 # At most two true copies per gene; exhaustive injective matching is transparent.
 best=0
 for i in range(-1,len(predictions)):
  for j in range(-1,len(predictions)):
   if i>=0 and i==j:continue
   score=0
   for p,t in zip([i,j],truth):
    if p<0:continue
    v=predictions[p]
    score+=int(t is not None and t in v and (compatible or v=={t}))
   best=max(best,score)
 return best

def gtf_calls(p):
 calls={g:[] for g in GENES}
 if not p.exists():return calls
 with gzip.open(p,'rt') as f:
  for l in f:
   c=l.rstrip().split('\t')
   if len(c)!=9 or c[2]!='transcript':continue
   a=dict(re.findall(r'(\w+) "([^"]*)"',c[8]));g=a.get('gene_name')
   if g in calls:
    # Immuannot consensus preserves the explicitly unresolved/new fields.
    consensus=a.get('consensus','')
    calls[g].append({'alleles':re.split(r'[,/;|]',consensus) if consensus else [],'raw':a,'source':str(p),'contig':c[0]})
 return calls

def metrics(calls,resolutions):
 out={}
 for res in resolutions:
  per_gene={}
  for g in GENES:
   ps=[values(c['alleles'],res) for c in calls[g]]
   ts=[next(iter(values([a],res))) for a in truth[g]]
   den=sum(t is not None for t in ts)
   per_gene[g]={'denominator':den,'correct':best_match(ps,ts),'compatible':best_match(ps,ts,True),'ambiguous':sum(len(v)>1 for v in ps),'unresolved':sum(v=={None} or not v for v in ps),'calls':len(ps),'normalized':[sorted(v,key=lambda x:str(x)) for v in ps]}
  n=sum(v['correct'] for v in per_gene.values())
  den=sum(v['denominator'] for v in per_gene.values())
  out[res]={'correct':n,'denominator':den,'accuracy':n/den,'compatible':sum(v['compatible'] for v in per_gene.values()),'per_gene':per_gene}
 return out

def exact_recovery(paths,contig_genes=None):
 seqs=[]
 for p in paths:
  for name,s in load_fasta(p).items():seqs.append((str(p),name,s))
 rc=str.maketrans('ACGTN','TGCAN');details=[]
 for gene in GENES:
  for t in truth_seq[gene]:
   q=t['sequence'];hits=[]
   for path,name,s in seqs:
    if contig_genes is not None and contig_genes.get(name)!=gene:continue
    for strand,query in [('+',q),('-',q.translate(rc)[::-1])]:
     at=s.find(query)
     if at>=0:hits.append({'file':path,'contig':name,'start0':at,'end0':at+len(q),'strand':strand})
   details.append({'gene':gene,'parent':t['parent'],'length':len(q),'exact':bool(hits),'hits':hits})
 # All truth sequences are distinct. Hits to both alleles must not overlap.
 for gene in GENES:
  ds=[d for d in details if d['gene']==gene]
  if all(d['exact'] for d in ds):
   assert any(a['file']!=b['file'] or a['contig']!=b['contig'] or a['end0']<=b['start0'] or b['end0']<=a['start0'] for a in ds[0]['hits'] for b in ds[1]['hits']), ('Overlapping allele matches',gene)
 return {'correct':sum(d['exact'] for d in details),'denominator':2*len(GENES),'both_copies':sum(all(d['exact'] for d in details if d['gene']==g) for g in GENES),'genes_denominator':len(GENES),'details':details}

def resources(p):
 if not p.exists():return None
 s=p.read_text();elapsed=re.search(r'Elapsed \(wall clock\) time.*?:\s+([\d:.]+)',s);rss=re.search(r'Maximum resident set size \(kbytes\):\s+(\d+)',s)
 seconds=None
 if elapsed:
  v=list(map(float,elapsed.group(1).split(':')));seconds=sum(x*60**i for i,x in enumerate(reversed(v)))
 return {'seconds':seconds,'max_rss_kib':int(rss.group(1)) if rss else None,'source':str(p)}

def t1k(p):
 out={g:[] for g in GENES}
 for l in p.read_text().splitlines():
  c=l.split('\t');g=c[0]
  if g not in GENES:continue
  for ai,qi in [(2,4),(5,7)]:
   if c[ai]!='.' and float(c[qi])>0:
    out[g].append({'alleles':c[ai].split(','),'quality':float(c[qi]),'raw':l,'source':str(p)})
  # A single reported allele with a missing second slot supplies one prediction.
  # T1K uses the same placeholder for missing and homozygous calls; do not infer duplication.
 return out

def spechla(p):
 lines=[l for l in p.read_text().splitlines() if l and not l.startswith('#')]
 out={g:[] for g in GENES}
 if len(lines)<2:return out
 row=dict(zip(lines[0].split('\t'),lines[1].split('\t')))
 for g in GENES:
  for i in (1,2):
   a=row.get(g.replace('-','_')+'_'+str(i),'-')
   if a not in ['-','NA','.','']:
    out[g].append({'alleles':[norm(x) for x in re.split(r'[,;/|]',a)],'source':str(p)})
 return out

def fufihla(p):
 out={g:[] for g in GENES}
 for l in p.read_text().splitlines():
  a=l.split()[0] if l.split() else '';g=a.split('*')[0]
  if g in GENES:
   out[g].append({'alleles':[a],'raw':l,'source':str(p)})
 return out

def score(root,verify=True):
 global GENES,GROUPS,truth,truth_seq
 root=Path(root);manifest=json.loads((root/'manifest.json').read_text())
 GENES=manifest['genes'];GROUPS=load_groups(root/manifest['group_map'])
 if verify:
  for name,expected in manifest['files'].items():
   assert hashlib.sha256((root/name).read_bytes()).hexdigest()==expected,('Changed input',name)
 truth={g:[] for g in GENES};truth_seq={g:[] for g in GENES}
 for parent in manifest['truth']:
  for g,calls in gtf_calls(root/parent['gtf']).items():
   assert len(calls)==1,(parent['parent'],g,calls)
   assert len(calls[0]['alleles'])==1
   truth[g].append(calls[0]['alleles'][0])
  for g in parent['sequences']:
   p=root/g['file'];seq=next(iter(load_fasta(p).values()))
   assert hashlib.sha256(seq.encode()).hexdigest()==g['sequence_sha256']
   truth_seq[g['gene']].append({'parent':parent['parent'],'sequence':seq,'source':str(p),'length':len(seq)})
 assert all(len(x)==2 for x in truth.values())
 rows=[]
 for r in manifest['runs']:
  calls={g:[] for g in GENES}
  parser={'immuannot':gtf_calls,'t1k':t1k,'spechla':spechla,'fufihla':fufihla}[r['format']]
  if r['status']!='FAILED':
   for name in r['calls']:
    for g,cs in parser(root/name).items():
     if 'contig_genes' in r:cs=[c for c in cs if r['contig_genes'].get(c.get('contig'))==g]
     calls[g].extend(cs)
  rs=[resources(root/p) for p in r['resources']]
  assert rs and all(x['seconds'] is not None and x['max_rss_kib'] for x in rs)
  total={'seconds':sum(x['seconds'] for x in rs),'max_rss_kib':max(x['max_rss_kib'] for x in rs)}
  row={'tool':r['tool'],'depth':r['depth'],'status':r['status'],'calls':calls,'typing':metrics(calls,['2','3','G'] if r['tool']=='t1k' else ['2','3','4','G']),'exact':None if r['tool']=='t1k' else exact_recovery([root/p for p in r['sequences']],r.get('contig_genes')),'resources':rs[0],'annotation_resources':rs[1:],'total_resources':total}
  if 'native_g_calls' in r:row['native_g_typing']=metrics(spechla(root/r['native_g_calls']),['G'])['G']
  rows.append(row)
 return {'genes':GENES,'depths':manifest['depths'],'truth':truth,'rows':rows}

def check_expected(actual,expected):
 assert actual['truth']==expected['truth']
 assert len(actual['rows'])==len(expected['rows'])
 assert {(r['tool'],r['depth']) for r in actual['rows']}=={(r['tool'],r['depth']) for r in expected['rows']}
 by_key={(r['tool'],r['depth']):r for r in expected['rows']}
 for row in actual['rows']:
  e=by_key[row['tool'],row['depth']]
  assert row['status']==e['status']
  for res,m in row['typing'].items():
   for key in ['correct','denominator','compatible']:assert m[key]==e['typing'][res][key],(row['tool'],row['depth'],res,key)
   for g in actual['genes']:
    for key in ['correct','denominator','compatible','ambiguous','unresolved','calls']:
     assert m['per_gene'][g][key]==e['typing'][res]['per_gene'][g][key],(row['tool'],row['depth'],res,g,key)
  if row['exact']:
   for key in ['correct','denominator','both_copies','genes_denominator']:assert row['exact'][key]==e['exact'][key]
  assert abs(row['total_resources']['seconds']-e['total_resources']['seconds'])<1e-7
  assert row['total_resources']['max_rss_kib']==e['total_resources']['max_rss_kib']

if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--check-expected',action='store_true');a=p.parse_args()
 result=score(a.input)
 if a.check_expected:check_expected(result,json.loads((a.input/'expected.json').read_text()))
 a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2)+'\n')
 print('Scored',len(result['rows']),'conditions; expected-score verification:',a.check_expected)
