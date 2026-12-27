#!/usr/bin/env python3
"""COSIGT inputs: target regions (loci.py: gene bodies plus 5 kb flanks on the MHC contig), the 108 panel assemblies and the workflow config."""
import json, os, subprocess
from pathlib import Path
C, W, GB = Path(os.environ['COSIGT_WORK']), Path(os.environ['WORK']), Path(os.environ['GB'])
refs = C/'references'; refs.mkdir(parents=True, exist_ok=True)
regions = [dict(gene=g, chrom=c, start=int(s), end=int(e))
           for c, s, e, g in (l.split('\t')[:4] for l in (GB/'loci.mhc.bed').read_text().splitlines())]
(refs/'regions.bed').write_text(''.join(f"{r['chrom']}\t{r['start']}\t{r['end']}\t{r['gene']}\t.\t2\n" for r in regions))
(refs/'regions.json').write_text(json.dumps(regions, indent=2)+'\n')
# COSIGT adds CHM13 itself (pansn_prefix), so its panel copy is excluded.
ids = [l.split('\t')[0] for l in (W/'panel/panel.109.fa.fai').read_text().splitlines()]
assert len(ids) == 109 and ids.count('CHM13#0#MHC') == 1
ids.remove('CHM13#0#MHC'); assert not any(i.split('#')[0] == 'HG002' for i in ids)
(refs/'assembly-ids.txt').write_text('\n'.join(ids)+'\n')
with (refs/'panel.108.fa').open('w') as out:
    subprocess.run(['samtools', 'faidx', '-r', str(refs/'assembly-ids.txt'), str(W/'panel/panel.109.fa')], stdout=out, check=True)
subprocess.run(['samtools', 'faidx', str(refs/'panel.108.fa')], check=True)
(refs/'assemblies.tsv').write_text(f'chromosome\tfasta\nMHC\t{refs}/panel.108.fa\n')
(refs/'samples.tsv').write_text('sample\talignment\n')
w = C/'workflow-graph'; w.mkdir(exist_ok=True)
if not (w/'workflow').exists():
    (w/'workflow').symlink_to(C/'software/cosigt/cosigt_smk/workflow', target_is_directory=True)
(w/'config').mkdir(exist_ok=True)
config = dict(output=str(C/'shared'), reference=str(W/'panel/reference.fa'), samples=str(refs/'samples.tsv'),
              regions=str(refs/'regions.bed'), allele_source='assemblies', assemblies=str(refs/'assemblies.tsv'),
              read_mode='short', pansn_prefix='CHM13#0#', tmpdir=str(C/'tmp'), wally_viz=False, svbyeye_viz=False,
              odgi_viz=False, pangene_viz=False, sv_calling=False, vcf=False)
(w/'config/config.yaml').write_text(json.dumps(config, indent=2)+'\n')  # JSON is valid YAML
(C/'provenance/protocol.json').write_text(json.dumps(dict(
    tool='COSIGT 0.2', workflow_commit='4b345e6c17c46665913e26c74069e03b76890ba1', genes=[r['gene'] for r in regions],
    region_definition='CHM13 Immuannot gene bodies plus 5 kb flanks, then impg boundary refinement with COSIGT defaults',
    reference_panel='108 non-HG002 MHC haplotypes plus CHM13'), indent=2)+'\n')
print(len(regions), 'regions')
