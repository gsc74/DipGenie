# MHC benchmark (HG002, cyclic PGGB graph, SR + Hi-C)

Scripts for the MHC experiments of the paper: DipGenie v2.1 and VG + HapCUT2 on nested short-read (SR) and Hi-C read sets of HG002 at 2x, 4x, 8x, 16x, 32x and all reads (Total), evaluated against GIAB v5.0q and the HG002 Q100 v1.1 assembly on CHM13 v2.0 (chr6:28,381,555–33,301,857). Both methods use the same cyclic PGGB graph of 108 MHC haplotypes plus CHM13 (HG002 excluded). DipGenie v2.1 runs with its defaults (`--top-h 101`) and `-R 18`. See the [MHC benchmark results](../../../../perf.md#2-mhc) and [gene recovery results](../../../docs/mhc_perf.md).

Stages run in order; each writes under `$WORK` and does not overwrite completed outputs.

| Stage | Script | Output in `$WORK` |
|---|---|---|
| 1. Download | [01_download/download.sh](01_download/download.sh) | `download/` |
| 2. Panel and graph | [02_panel/prepare.sh](02_panel/prepare.sh), [02_panel/graph.sh](02_panel/graph.sh), [02_panel/indexes.sh](02_panel/indexes.sh) | `panel/`, `truth/`, `graphs/` |
| 3. Reads | [03_reads/prepare_reads.sh](03_reads/prepare_reads.sh) | `reads/{SR,HiC}/<depth>/` |
| Preflight | [preflight.sh](preflight.sh) | `PREFLIGHT.json` |
| 4. DipGenie v2.1 | [04_dipgenie/run.sh](04_dipgenie/run.sh) | `runs/<SR,mixed>/<depth>/DipGenie-v2/` |
| 5. VG + HapCUT2 | [05_baselines/run.sh](05_baselines/run.sh) | `runs/<SR,mixed>/<depth>/VG/` |
| 6. Evaluation | [06_evaluation/rephase.sh](06_evaluation/rephase.sh), [06_evaluation/genes.sh](06_evaluation/genes.sh), [06_evaluation/summarize.py](06_evaluation/summarize.py) | `<run>/evaluation/`, `<run>/phasing/`, `results/` |
| 7. SNP error analysis | [08_snp_errors/snp_errors.sh](08_snp_errors/snp_errors.sh) | `snp-errors/<mode>.tsv` |
| Sweeps | [sweep.sh](sweep.sh) | `$WORK-sweeps/<tag>/` |
| Four-sample reads and gene recovery | [09_samples](09_samples/align_select.sh), [10_gene_baselines](10_gene_baselines/README.md) | `samples/<sample>/` |

## Setup

Build DipGenie (`make` in the repository root), copy [config.example.sh](config.example.sh), edit `REPO`, `WORK` and the tool paths, and export it:

```bash
export CONFIG=/abs/path/config.sh
E=data/expts/Reproduce/MHC
bash $E/01_download/download.sh --reads
bash $E/02_panel/prepare.sh && bash $E/02_panel/graph.sh && bash $E/02_panel/indexes.sh
bash $E/03_reads/prepare_reads.sh
bash $E/preflight.sh
```

Read subsets are rebuilt from the read IDs in [data.zip](data.zip) and checked against their checksums.

## Runs

```bash
for depth in 2x 4x 8x 16x 32x Total; do bash $E/run.sh $depth; done
```

For each depth and read set (SR, SR + Hi-C), `run.sh` runs DipGenie v2.1 and VG + HapCUT2, calls variants from both haplotypes with PAV (haplotype calls merged only when identical, `nr::exact:match`, so that the VCF keeps each haplotype's allele and the evaluation does not depend on haplotype order), evaluates them, and rephases them with the truth phase (diagnostic).

## Evaluation

```bash
bash $E/06_evaluation/genes.sh                             # gene recovery -> results/genes.json
$PYTHON $E/06_evaluation/summarize.py > results/summary.tsv
bash $E/08_snp_errors/snp_errors.sh mixed                  # and SR
```

- **SNP and SV F1:** hap.py (vcfeval) and Truvari against GIAB v5.0q, as for chromosome 1.
- **Switch and Hamming error, phase-block N50:** yak trioeval and Merqury with the Q100 parental 31-mers, on the DipGenie haplotypes and on CHM13 with the VG phased calls applied.
- **Truth-guided rephasing** ([rephase.py](06_evaluation/rephase.py), [oracle_phase.py](06_evaluation/oracle_phase.py)): calls keep their genotypes and take the truth phase where they match a truth heterozygote; the remaining error is due to genotypes.
- **Approximation ratios** and **time and memory:** from `inference/run.tsv` and `/usr/bin/time`.
- **Gene recovery:** Immuannot annotation and one-to-one matching to the 71 Q100 gene copies at ≥99.9% identity.
- **SNP errors:** hap.py TP, FN and FP split by match type.

## Sweeps

```bash
for ne in 622 2500 5000 7500; do bash $E/sweep.sh Ne$ne $ne 1 2x Total; done   # R = 2, 4, 8, 14
for l in 0 1/2 3/2; do bash $E/sweep.sh lam${l/\//_} 9809 $l 2x Total; done      # λ, R = 18
```

R follows from Ne with the Li–Stephens expectation (L = 4,920,303, 0.46 cM/Mb from [Sun et al. 2022](https://doi.org/10.1016/j.jgg.2022.03.006), 101 retained paths).

## Read selection and gene recovery on four samples

All MHC short-read sets, for HG002 and for gene recovery on HG005, HG01106 and HG02055 (Mishra et al. 2026,
Table S4), are made as for chromosome 1: the whole-genome reads are aligned to CHM13 with
`bwa-mem2 mem -K 100000000`, pairs with both mates aligned inside the MHC are kept, and nested 2x..Total sets
are taken by aligned depth in one fixed random order (seed 42; [select_mhc.py](09_samples/select_mhc.py), which
reuses the chromosome 1 selection code). [update_bundle.py](09_samples/update_bundle.py) records HG002's sets in
[data.zip](data.zip). Truth MHC haplotypes are from DiGi ([Zenodo 24690644](https://zenodo.org/records/24690644)).
I002C is not included: its short-read WGS run (SRR35993085) has no data in SRA, and the other public Illumina
runs of this sample are Hi-C-like (proximity-ligation) reads.

```bash
for s in HG002 HG005 HG01106 HG02055; do
  bash $E/09_samples/download_sample.sh $s && bash $E/09_samples/align_select.sh $s
  $PYTHON $E/09_samples/run_sample.py $s $READS/$s && bash $E/09_samples/genes_sample.sh $s   # DipGenie v2.1, VG
done
```

COSIGT and Locityper on the same reads and panel: [10_gene_baselines](10_gene_baselines/README.md).
