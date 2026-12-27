# MHC gene recovery

Gene copies that DipGenie v2.1, VG, COSIGT and Locityper reconstruct for four genomes absent from the panel, with short reads only, following [Mishra et al. 2026](https://doi.org/10.64898/2026.11.15.766871).

## Setup

- **Samples:** HG002 (truth: HG002 Q100 v1.1) and HG005, HG01106, HG02055 (truth: MHC haplotypes that Mishra et al. extracted from [HPRC release 2](https://doi.org/10.64898/2026.07.21.739710) assemblies, [Zenodo 24690644](https://zenodo.org/records/24690644)). I002C is not included: its short-read WGS run (SRR35993085) has no data in SRA, and its other public Illumina runs are Hi-C-like (proximity-ligation) reads.
- **Reads:** whole-genome Illumina reads aligned to CHM13; pairs with both mates inside the MHC, nested sets of 1×–32× aligned depth and all pairs (Total).
- **Panel:** the 108 haplotypes and CHM13 of the MHC graph for all methods. DipGenie v2.1 and VG infer the whole MHC; COSIGT and Locityper choose a haplotype pair per gene, on loci defined by the gene bodies on CHM13 plus 5 kb. HLA-DRB4, HLA-DRB5 and HLA-Y are not annotated on CHM13 and cannot be targeted by these two tools.
- **Scoring:** [Immuannot](https://github.com/YingZhou001/Immuannot) annotation of the 39 genes of Mishra et al.; a true copy is recovered if it matches an inferred copy one-to-one at ≥99.9% alignment identity ([minimap2](https://github.com/lh3/minimap2) `-x asm20`). For COSIGT and Locityper, each gene is compared only with the haplotypes chosen for its locus.

## Recovered gene copies (≥99.9% identity)

| Sample (copies) | Method | 1× | 2× | 4× | 8× | 16× | 32× | Total |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|
| HG002 (71) | DipGenie v2.1 | **63** | 64 | **70** | **71** | **71** | **71** | **71** |
|  | VG | 25 | 37 | 60 | 68 | 69 | 70 | **71** |
|  | COSIGT | 61 | **65** | **70** | 69 | 69 | 70 | 70 |
|  | Locityper | 43 | 56 | 66 | 70 | 68 | 69 | 69 |
| HG005 (64) | DipGenie v2.1 | **59** | **60** | **60** | **61** | **61** | **61** | **61** |
|  | VG | 39 | 44 | 54 | 59 | 59 | 58 | 60 |
|  | COSIGT | 55 | 57 | 57 | 58 | 59 | 59 | 59 |
|  | Locityper | 41 | 55 | 56 | 58 | 59 | 59 | 59 |
| HG01106 (74) | DipGenie v2.1 | **67** | **66** | 66 | 66 | 65 | 66 | 65 |
|  | VG | 24 | 29 | 66 | 67 | 67 | **71** | **71** |
|  | COSIGT | 62 | 65 | **69** | **69** | **69** | 69 | 69 |
|  | Locityper | 46 | 58 | 66 | **69** | **69** | 69 | 69 |
| HG02055 (68) | DipGenie v2.1 | **65** | **63** | **65** | **65** | **65** | **66** | **66** |
|  | VG | 23 | 29 | 60 | **65** | **65** | 65 | 65 |
|  | COSIGT | 56 | 61 | 63 | 62 | 63 | 63 | 63 |
|  | Locityper | 39 | 53 | 62 | 64 | 64 | 64 | 64 |

Most per sample and depth in bold.

![Alignment identity of the true gene copies](figures/mhc_gene_identity.png)

Alignment identity of each true gene copy: 100%, 99.9–<100%, 99.5–<99.9% and <99.5%; no call: no matching inferred copy; not evaluated: genes the per-locus tools cannot target.

## Runtime and memory

Median over the four samples; 64 cores. DipGenie: inference; VG: k-mer counting and haplotype sampling; COSIGT: read alignment and genotyping; Locityper: preprocessing and genotyping.

| Depth | DipGenie v2.1 time | VG time | COSIGT time | Locityper time | DipGenie v2.1 RSS (GiB) | VG RSS (GiB) | COSIGT RSS (GiB) | Locityper RSS (GiB) |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 1× | 0:01:39 | 0:00:04 | 0:00:35 | 0:00:40 | 6.4 | 0.6 | 0.9 | 12.3 |
| 2× | 0:01:40 | 0:00:04 | 0:01:00 | 0:00:29 | 6.6 | 0.6 | 1.4 | 12.3 |
| 4× | 0:02:47 | 0:00:04 | 0:00:29 | 0:00:29 | 7.0 | 0.7 | 1.6 | 12.4 |
| 8× | 0:02:42 | 0:00:05 | 0:00:29 | 0:00:25 | 7.4 | 0.7 | 2.2 | 12.5 |
| 16× | 0:02:41 | 0:00:05 | 0:00:32 | 0:00:25 | 7.8 | 0.7 | 2.9 | 12.8 |
| 32× | 0:02:47 | 0:00:05 | 0:00:34 | 0:00:28 | 8.0 | 1.3 | 4.3 | 13.0 |
| Total | 0:02:54 | 0:00:05 | 0:00:35 | 0:00:29 | 8.2 | 1.6 | 5.1 | 13.1 |

[Scripts to reproduce these results](../expts/Reproduce/MHC).
