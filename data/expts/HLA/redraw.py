#!/usr/bin/env python3
"""Re-score hla_data.zip and regenerate the reported figures."""
import argparse,json,shutil,tempfile,zipfile
from pathlib import Path
from score import score,check_expected
from plot import plot

def main():
 here=Path(__file__).resolve().parent;docs=here.parents[1]/'docs'
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,default=here/'hla_data.zip');p.add_argument('--output-dir',type=Path,default=docs/'figures');p.add_argument('--site-figures',type=Path);p.add_argument('--results',type=Path);a=p.parse_args()
 with tempfile.TemporaryDirectory(prefix='hla-score-') as tmp:
  root=Path(tmp)
  with zipfile.ZipFile(a.archive) as z:
   for n in z.namelist():
    assert not Path(n).is_absolute() and '..' not in Path(n).parts,n
   z.extractall(root)
  result=score(root);check_expected(result,json.loads((root/'expected.json').read_text()))
  plot(result,a.output_dir)
  if a.results:a.results.write_text(json.dumps(result,indent=2)+'\n')
  if a.site_figures:
   a.site_figures.mkdir(parents=True,exist_ok=True)
   for pth in a.output_dir.glob('hla_*.*'):shutil.copy2(pth,a.site_figures/pth.name)
 print(f"Verified all {len(result['rows'])} conditions against the audited results; regenerated figures.")
if __name__=='__main__':main()
