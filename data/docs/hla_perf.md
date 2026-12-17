# HLA typing by genome inference at low read depth

We compare HLA allele typing from pangenome-based genome inference with targeted HLA typing and regional HiFi assembly in HG002. We evaluate HLA-A, HLA-B, HLA-C, HLA-DRB1, HLA-DQA1 and HLA-DQB1 against the [T2T HG002 Q100 v1.1 assemblies](https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/HG002/assemblies/hg002v1.1.fasta.gz). Allele typing and complete gene-sequence recovery are evaluated separately.

## Summary

At 2× Illumina read depth, `DipGenie v2 + Immuannot` identifies all 12 allele copies correctly at both two- and three-field resolution. It retains this accuracy at every tested depth. COSIGT + Immuannot identifies 9/12 copies at 2× and reaches 12/12 from 16× Illumina depth at both resolutions. At 4× and 8×, DipGenie v2 also recovers 11 of the 12 complete Q100 gene sequences exactly, compared with 10 for FuFiHLA and two and five, respectively, for hifiasm using HiFi reads at the same nominal depths.

These results support low-depth HLA typing by genome inference in this HG002 comparison. Correct allele names do not establish complete sequence recovery: paternal HLA-DRB1 is not recovered exactly by DipGenie v2 at any tested depth. Hifiasm recovers all 12 complete sequences at Total HiFi input.

## Experimental design

**Inputs.** We evaluate Illumina paired-end reads and PacBio HiFi reads from the HG002 major histocompatibility complex (MHC), spanning CHM13 v2.0 chromosome 6:28,381,555–33,301,857. The datasets and available read counts are listed below.

| Input | Dataset | Regional reads at Total | Total read depth |
|---|---|---:|---:|
| Illumina paired-end (2 × 250 bp) | [SRR11321732](https://www.ncbi.nlm.nih.gov/sra/?term=SRR11321732) | 639,769 pairs | 65.01× |
| PacBio Revio HiFi | [SRR34290934](https://www.ncbi.nlm.nih.gov/sra/?term=SRR34290934) | 9,870 reads | 38.08× |

For each read type, we evaluate a series of nested MHC subsets at 2×, 4×, 8×, 16×, 32× and Total. Methods using the same read type receive identical subsets. Read depth is the number of input bases divided by the haploid MHC length of 4,920,303 bases. These labels describe nominal MHC read depth; depth at individual HLA genes can differ. No Hi-C reads are used. Total uses all available regional reads and is not a matched-read-depth comparison.

**Reference panel.** DipGenie v2 uses a cyclic PGGB graph constructed from [108 reference MHC haplotypes](https://zenodo.org/records/24690644), excluding HG002, plus CHM13 v2.0. The graph contains 109 reference paths. DipGenie v2 selects 51 paths internally and uses a recombination bound of R = 18 across the inferred pair. COSIGT constructs a separate graph for each HLA locus from the same panel, starting from CHM13 gene coordinates with 5 kb flanks and refining the boundaries to retain all 109 reference haplotypes at each locus. It selects two reference haplotypes per locus; Immuannot assigns HLA allele names to their sequences.

| Tool or pipeline | Version / commit | Description |
|---|---|---|
| `DipGenie v2 + Immuannot` | v2.0; `b3455553783f`; Immuannot `31362c370123` | Infers two MHC haplotypes from Illumina reads and the pangenome graph; Immuannot assigns HLA allele names to the inferred sequences. [Doan and Chandra](https://doi.org/10.64898/2026.11.30.770268) |
| `COSIGT + Immuannot` | 0.2; workflow `4b345e6c17c4`; Immuannot `31362c370123` | Selects the haplotype pair whose graph-node coverage profile best matches the Illumina reads by cosine similarity. [Bolognini et al.](https://doi.org/10.1186/s13059-026-04242-4) |
| `SpecHLA` | 1.0.14; FreeBayes 1.3.2 | Reconstructs HLA sequences and assigns allele names from Illumina reads. [Wang et al.](https://doi.org/10.1016/j.crmeth.2023.100589) |
| `T1K` | 1.0.10-r263; `9f09f4dccee4` | Infers HLA genotypes from read alignments to allele references. [Song et al.](https://doi.org/10.1101/gr.277585.122) |
| `FuFiHLA` | 0.2.4 | Reconstructs HLA consensus sequences and assigns allele names from HiFi reads. [Hu et al.](https://doi.org/10.1093/bioinformatics/btag231) |
| `hifiasm + Immuannot` | 0.25.0-r726; `ec9a8b222d14`; Immuannot `31362c370123` | Assembles MHC HiFi reads without a reference panel; Immuannot assigns HLA allele names to the assembled sequences. [Cheng et al.](https://doi.org/10.1038/s41587-022-01261-x) |

We use IPD-IMGT/HLA 3.55.0 for Immuannot, T1K and SpecHLA allele annotation. SpecHLA retains its bundled mapping scaffold and population-frequency resources. FuFiHLA uses its native 3.59.0 bundle because its custom-reference option does not replace every internal annotation reference. We verified that the reference alleles named by the Q100 annotations have identical sequences in both releases; differences elsewhere in the databases may still affect inference.

We retain the tools' default inference thresholds. The 2×–16× HiFi comparisons are below [hifiasm's usual minimum of 13× per haplotype](https://hifiasm.readthedocs.io/en/latest/faq.html#what-is-the-minimum-read-coverage-required-for-hifiasm), approximately 26× under our depth definition. We therefore interpret these as comparisons at matched nominal read depths, not as optimal assembly conditions. OptiType does not support all six genes and is excluded from this comparison.

## Evaluation

**Allele typing accuracy** is the proportion of Q100 allele copies assigned the correct name at the stated resolution. We match predictions to truth one-to-one within each gene, independently of parental ordering. Missing and unresolved calls count as incorrect. We do not select an alternative from an ambiguous call using the truth; all alternatives must agree at the evaluated resolution. We follow [T1K's recommendation](https://github.com/mourisl/T1K#inputoutput) to exclude calls with quality at most zero.

Two-field names distinguish protein sequences; the third field distinguishes synonymous coding differences, and the fourth distinguishes noncoding differences. We use the [standard HLA nomenclature](https://hla.alleles.org/pages/nomenclature/naming_alleles/) and score numeric fields, without separately evaluating expression-status suffixes. Two- and three-field accuracy use all 12 copies. Four-field accuracy uses 11 because the [Immuannot](https://doi.org/10.1101/gr.278985.124) annotation assigns paternal Q100 HLA-DRB1 the consensus `DRB1*04:02:01:new`, without a resolved fourth-field name. The same copy is excluded for every method at four fields; T1K's selected configuration reports up to three fields.

**Exact gene-sequence recovery** requires the complete annotated Q100 sequence with no substitutions, insertions, deletions or ambiguous bases, in either orientation. We evaluate all 12 sequences, including paternal HLA-DRB1. A gene passes the both-copy criterion only when two nonoverlapping output intervals match its two Q100 copies. For COSIGT, we evaluate each gene only in the two sequences selected for that locus. These metrics assess sequence content, not phase between genes. We do not substitute database sequences for predicted allele names; T1K is therefore excluded from sequence recovery.

**Runtime and peak memory** include inference or assembly followed by Immuannot where applicable. We sum sequential elapsed times and report their maximum resident set size (RSS), measured with GNU time. We run all jobs on the same Intel® Xeon® Platinum 8592+ configuration with 64 physical cores and 512 GiB of memory. FuFiHLA uses its internal thread settings. We report one measured run per pipeline and read depth. COSIGT timing includes the initial alignment of regional reads, genotyping, extraction of the selected sequences and Immuannot annotation. Reference preparation and regional read extraction are excluded. DipGenie v2 and hifiasm reconstruct the MHC, whereas the targeted tools process their supported gene sets, so the computational workloads differ.

## Results

### Allele typing accuracy

DipGenie v2 + Immuannot achieves 12/12 correct calls at both two- and three-field resolution from 2×. COSIGT + Immuannot identifies 9/12 copies correctly at 2× and 4×, 11/12 at 8×, and 12/12 from 16× at both resolutions. FuFiHLA and hifiasm + Immuannot reach the same result from 16×. SpecHLA and T1K each reach 11/12 at two fields with Total Illumina input (Figure 1). T1K's low-depth outputs include ambiguous alternatives; the main comparison credits only calls resolved at the evaluated resolution. For the six evaluated genes, SpecHLA returns no calls at 2×–4×; at 8×, four calls are incorrect and eight copies are uncalled.

<!-- BEGIN GENERATED FIGURE 1 -->
[![Two-field and three-field HLA typing accuracy](figures/hla_typing.png)](figures/hla_typing.svg)

**Figure 1. HLA allele typing accuracy.** We compare two-field (left) and three-field (right) accuracy across the six genes. Bars give percentages and labels give correct copies out of 12. DipGenie v2, COSIGT, SpecHLA and T1K use Illumina reads; FuFiHLA and hifiasm use HiFi reads. Failed denotes FuFiHLA's execution failure at 2× after no HLA-A reads passed its read-selection step. Hatched bars mark hifiasm's incomplete 2× output; missing copies remain in the denominator. Total uses different available read depths for the two technologies.
<!-- END GENERATED FIGURE 1 -->

At four fields, DipGenie v2 identifies 11/11 evaluable allele copies correctly at 4× and 8× and 10/11 at the remaining tested depths. COSIGT + Immuannot identifies 7/11 at 2×, 8/11 at 4×, and 10/11 from 8×. FuFiHLA and hifiasm + Immuannot reach 11/11 from 16×. The complete results, including four-field calls and ambiguity counts, are retained in [hla_data.zip](../expts/HLA/hla_data.zip).

### Exact gene-sequence recovery

DipGenie v2 recovers 10/12 complete gene sequences at 2× and 11/12 at 4× and 8×. At 16× and above it recovers 10/12, with differences in paternal HLA-C and HLA-DRB1 despite correct two- and three-field names. COSIGT recovers 7/12 at 2×, 8/12 at 4×, and 10/12 from 8×. FuFiHLA recovers 11/12 from 16×, and hifiasm recovers 11/12 at 16×–32× and 12/12 at Total (Figure 2). SpecHLA's returned sequences contain masked bases or sequence differences, so none meet the exact full-gene criterion.

<!-- BEGIN GENERATED FIGURE 2 -->
[![Exact recovery of HLA gene copies and both copies of each gene](figures/hla_recovery.png)](figures/hla_recovery.svg)

**Figure 2. Exact gene-sequence recovery.** We count complete Q100 copies recovered without differences (left; denominator 12) and genes for which both copies are exact (right; denominator six). A match must span the complete Q100 gene sequence. Hatched bars mark hifiasm’s incomplete 2× output; Failed denotes FuFiHLA’s execution failure. T1K reports allele calls rather than reconstructed gene sequences and is omitted.
<!-- END GENERATED FIGURE 2 -->

### Processing time and peak memory

At 2×, DipGenie v2 + Immuannot takes 134.20 seconds with peak RSS of 14.48 GiB; the inference stage takes 105.17 seconds and has a peak RSS of 2.92 GiB. COSIGT + Immuannot takes 33.33 seconds and 15.82 GiB, while T1K takes 6.13 seconds and 2.82 GiB at this depth (Figure 3).

<!-- BEGIN GENERATED FIGURE 3 -->
[![HLA pipeline elapsed time and peak resident set size](figures/hla_runtime.png)](figures/hla_runtime.svg)

**Figure 3. Processing time and peak memory.** We show elapsed seconds (left) and peak RSS in GiB (right), including Immuannot for DipGenie v2, COSIGT and hifiasm. Both vertical axes use logarithmic scales. Failed FuFiHLA runs are not plotted as successful measurements. Hifiasm's 2× time includes annotation of its available output, although its second haplotype is empty. Stage-specific measurements and all numerical results are included in [hla_data.zip](../expts/HLA/hla_data.zip).
<!-- END GENERATED FIGURE 3 -->

## Conclusion

The HG002 results show that pangenome-based genome inference can support two- and three-field HLA typing at 2× Illumina read depth. Correct two- and three-field allele names can coexist with sequence differences in the inferred haplotypes, so we assess complete gene-sequence recovery separately. Additional samples, read lengths and reference panels are needed to determine how broadly the low-depth typing result holds.

## Reproducibility

The [HLA reproduction scripts](../expts/HLA/README.md) document the regional read inputs and genome-reconstruction requirements and provide commands for HLA typing, annotation, scoring and plotting. Supporting sequences, allele calls and resource measurements are included in [hla_data.zip](../expts/HLA/hla_data.zip). FuFiHLA's 2× failure and hifiasm's incomplete 2× output are retained explicitly. No whole-genome read processing is required by the HLA workflow.
