#!/usr/bin/env python3
import csv,json,subprocess,sys,os
from pathlib import Path
C=Path(os.environ['COSIGT_WORK']);depth=sys.argv[1];w=C/'runs'/depth;records=[]
with (w/'selected.fa').open('w') as out:
 for r in json.loads((C/'references/regions.json').read_text()):
  region=f"MHC_{r['start']}_{r['end']}";folder=w/f'output/cosigt/HG002/MHC/{region}'
  f=folder/f'{region}.cosigt_genotype.tsv';rows=list(csv.DictReader(f.open(),delimiter='\t'));assert len(rows)==1
  row=rows[0];fasta=C/f'shared/bedtools/getfasta/MHC/{region}/{region}.fasta.gz'
  for n in [1,2]:
   name=row[f'haplotype.{n}'];assert name and name!='NA'
   native=subprocess.check_output(['samtools','faidx',str(fasta),name],text=True)
   seq=''.join(native.splitlines()[1:]);assert seq
   lengths={line.split('\t')[0]:int(line.split('\t')[1]) for line in Path(str(fasta)+'.fai').read_text().splitlines()}
   assert len(seq)==lengths[name],(name,len(seq),lengths[name])
   label=f"{r['gene']}_copy{n}"
   out.write(f'>{label}\n{seq}\n')
   records.append({'gene':r['gene'],'copy':n,'contig':label,'panel_haplotype':name,'length':len(seq),'genotype_file':str(f)})
(w/'selected.json').write_text(json.dumps(records,indent=2)+'\n')

(w/'hardware.txt').write_text(subprocess.check_output(['hostname'],text=True)+subprocess.check_output(['lscpu'],text=True)+Path('/proc/meminfo').read_text().splitlines()[0]+'\n')
