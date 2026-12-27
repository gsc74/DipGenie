# Gene-recovery baselines: COSIGT and Locityper

Per-locus genotypers for the MHC gene-recovery comparison. Both tools choose, for each target gene, a pair of
haplotypes from the same panel as DipGenie v2.1 and VG (108 non-HG002 MHC haplotypes plus CHM13), from the same
nested short-read sets (`09_samples/select_mhc.py`). Everything is on CHM13 v2.0.

- **Loci** ([loci.py](loci.py)): the 39 genes of [Mishra et al. 2026](https://doi.org/10.64898/2026.11.15.766871),
  as gene bodies from the Immuannot annotation of the CHM13 MHC plus 5 kb on each side (both tools fail on short
  loci such as the 635 bp HLA-N body). HLA-DRB4, HLA-DRB5 and HLA-Y are not annotated on CHM13 and cannot be targeted.
- **Locityper** 1.8.2 ([locityper.sh](locityper.sh)): the commands of Mishra et al. (Supplementary Tables S5–S6).
  The reads cover only the MHC, so `preproc` estimates background depth and insert size on the MHC (`-b`).
- **COSIGT** 0.2 ([cosigt.sh](cosigt.sh), workflow `4b345e6`): its standard workflow, with one PGGB graph per locus
  after `impg refine` of the locus boundaries; its conda environments are pinned in [pins/](pins).
- **Scoring** ([score_sample.sh](score_sample.sh)): `06_evaluation/genes.py` as for DipGenie and VG, except that
  each true gene is compared only with the two sequences selected for its own locus ([selected.py](selected.py)).
  A gene the tool cannot target or fails to genotype counts as not recovered.

Add `READS` (the `select_mhc.py` output root) and `LOCITYPER_ENV` to the config, then:

```bash
export CONFIG=/abs/config.sh; B=data/expts/Reproduce/MHC/10_gene_baselines
bash $B/reference_annotation.sh                  # CHM13 annotation and loci
bash $B/locityper.sh database
bash $B/cosigt.sh install && bash $B/cosigt.sh prepare
for d in 2x 4x 8x 16x 32x Total; do bash $B/locityper.sh run HG005 $d; bash $B/cosigt.sh run HG005 $d; done
bash $B/score_sample.sh HG005                    # $WORK/samples/HG005/gene-evaluation-baselines/genes.json
```
