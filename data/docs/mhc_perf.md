# Diploid genome inference in the HG002 MHC region

We compare pangenome-based diploid genome inference from Illumina paired-end reads with de novo assembly from PacBio HiFi reads in the HG002 major histocompatibility complex (MHC), with and without Hi-C. De novo genome assembly reconstructs a genome from its sequencing reads without using an existing genome sequence to guide reconstruction.

## Summary

We find that pangenome-based inference achieves similar structural variant F1 (SV F1) to HiFi assembly in the HG002 MHC at 32× read depth with Hi-C: 0.9262 for DipGenie v2 and 0.9259 for hifiasm. At Total with Hi-C, DipGenie v2 has higher SV F1 (0.9627 vs. 0.9259). Total uses all available MHC reads for each read type, so the Illumina and HiFi read depths differ (Figure 1).

At Total with Hi-C, `DipGenie v2` recovers 70 of 71 annotated gene copies from the T2T HG002 Q100 v1.1 assembly at ≥99.9% alignment identity. Both copies meet this threshold for 34 of the 35 genes with maternal and paternal Q100 annotations (97.14%), compared with 35 of 35 for hifiasm (Figure 4). Adding Hi-C reduces `DipGenie v2`’s Hamming error rate from 45.62% to 0.80%. Hifiasm retains higher SNP F1 and lower phasing error at 32× and Total with Hi-C (Figures 1–2).

## Experimental design

**Reference panel.** We construct a cyclic PGGB graph from [108 MHC haplotypes from 54 diploid samples](https://zenodo.org/records/24690644), excluding HG002, plus CHM13 v2.0. DipGenie v2 and VG use this graph directly.

We [project the graph onto CHM13](https://pangenie.readthedocs.io/en/latest/input.html#creating-a-pangenome-input-vcf-from-a-pangenome-graph) to produce [PanGenie](https://doi.org/10.1038/s41588-022-01043-w)’s phased VCF of nonoverlapping, sequence-resolved variants. [DipGenie v1](https://doi.org/10.1101/2025.11.26.690754) builds a DAG from the same VCF. The inference pipelines share the source panel and, at each depth, the Illumina reads. The region spans 4,920,303 bases on CHM13 chromosome 6:28,381,555–33,301,857.

| Input representation | Construction | Graph topology | Methods |
|---|---|---|---|
| PGGB graph in GFA format | We build the graph from the 108 panel haplotypes and CHM13 using `PGGB 0.7.4` ([parameters](../expts/MHC/02_panel/graph.sh)). | Cyclic, with 109 reference paths. | `DipGenie v2`; `VG + HapCUT2` |
| Phased VCF panel | We project the PGGB graph onto CHM13 and obtain 58,915 nonoverlapping variant records ([procedure](../expts/MHC/02_panel/indexes.sh)). | Represents an acyclic graph of variants ordered along CHM13; the PGGB graph's cyclic topology is not retained. | `PanGenie + HapCUT2`; input to the v1 DAG construction below |
| VCF-derived graph in GFA format | We construct forward allele paths from the phased VCF and CHM13 sequence ([script](../expts/MHC/02_panel/vcf_dag.py)). | Acyclic, with 109 reference paths; every edge advances in vertex order. | `DipGenie v1`; `DipGenie v1 + HapCUT2` |

See the [graph validation](../expts/MHC/02_panel/validate_graph.py) and [VCF projection audit](../expts/MHC/02_panel/projection_audit.py) for panel representation differences.

**Input reads.** We use HG002 reads throughout. We select Illumina reads by alignment to CHM13 and a separate MHC panel that excludes HG002, then use the same selected reads for all inference methods. For hifiasm, we retain full HiFi reads whose primary alignments overlap the MHC on CHM13; assembly uses the selected reads without a reference sequence or panel.

| Read type | Dataset (SRA/source) | MHC input | Total read depth |
|---|---|---:|---:|
| Illumina paired-end | [SRR11321732](https://www.ncbi.nlm.nih.gov/sra/?term=SRR11321732) | 639,769 pairs | 65.01× |
| Hi-C | [Jarvis et al.][jarvis2022] | 595,060 pairs | 57.50× |
| PacBio Revio HiFi | [SRR34290934](https://www.ncbi.nlm.nih.gov/sra/?term=SRR34290934) | 9,870 reads | 38.08× |

[jarvis2022]: https://doi.org/10.1038/s41586-022-05325-5

We use nested subsets at 2×, 4×, 8×, 16×, 32× and Total read depth. We calculate read depth relative to the haploid MHC length for each read type, counting only bases aligned within the MHC for Hi-C. All methods using Hi-C receive the same subset at each depth.

| Tool or pipeline | Version / commit | Description |
|---|---|---|
| `DipGenie v2` | v2.0; `b3455553783f` | Jointly infers both haplotypes from Illumina reads, with or without Hi-C, using the cyclic PGGB graph. |
| `DipGenie v1` / `DipGenie v1 + HapCUT2` | v1.0; `1bc7f6fc4d27`; HapCUT2 1.3.4 | Requires a DAG; we use the VCF-derived graph described above. We retain native phasing for Illumina-only runs and use HapCUT2 for Illumina + Hi-C. |
| `VG + HapCUT2` | VG 1.78.0; HapCUT2 1.3.4 | Samples haplotypes from the cyclic PGGB graph and phases the calls with the corresponding read inputs. |
| `PanGenie + HapCUT2` | PanGenie 4.2.2; HapCUT2 1.3.4 | Uses the phased VCF panel to call HG002 genotypes from Illumina reads; HapCUT2 then phases those calls. |
| `hifiasm` | 0.25.0-r726; `ec9a8b222d14` | Assembles regional HiFi reads with or without Hi-C. Assembly does not use a reference panel or HG002 truth sequence. [Method](https://doi.org/10.1038/s41587-022-01261-x) |

See the [MHC scripts README](../expts/MHC/README.md#configuration-and-software) for tool versions and build details.

The 2×–16× HiFi runs are below [hifiasm’s usual minimum](https://hifiasm.readthedocs.io/en/latest/faq.html#what-is-the-minimum-read-coverage-required-for-hifiasm) of 13× per haplotype (about 26× here). This is a regional assembly benchmark, not [whole-genome assembly](https://doi.org/10.1038/s41587-022-01261-x); matched read depths do not make Illumina and HiFi equivalent.

DipGenie v2 selects 51 of 109 reference paths; v1 uses all 109. Their [recombination bounds](../expts/MHC/04_dipgenie/recombination_bound.py) are 18 and 10, respectively, across both inferred haplotypes.

We performed inference and assembly using 64 physical cores on Intel® Xeon® Platinum 8592+ nodes with 512 GiB RAM. For DipGenie v1, VG and PanGenie, we use HapCUT2 to phase the Illumina-only genotypes with Illumina and Hi-C reads. DipGenie’s recombination bounds apply only to its own inference. We did not run [DiGi](https://doi.org/10.64898/2026.11.15.766871) because we lacked a Gurobi license.

## Evaluation

We use the same CHM13 v2.0 [GIAB HG002 v5.0q benchmark](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/NIST_HG002_v5.0q_variant-benchmarksets_README.md) for all methods: 15,357 normalized SNPs and 88 SVs in the respective MHC benchmark regions. The truth calls derive from the T2T HG002 Q100 v1.1 diploid assembly.

**Variant calling.** We call variants against CHM13 v2.0 with [PAV 2.4.6](https://github.com/EichlerLab/pav/tree/88df4dbfa59846b62e2d240b052b069a359ac22e) for DipGenie v1, DipGenie v2, VG and hifiasm. We use PanGenie’s own calls. We selected PAV because it yielded higher SNP and SV F1 than dipcall on the same DipGenie v2 and VG sequences at all six depths ([caller comparison](../expts/MHC/data.zip)). We measure F1 before external phasing, so the HapCUT2 pipelines share their F1 scores with and without Hi-C.

- **SNP F1** is the harmonic mean of genotype-aware precision and recall, computed with `hap.py 0.3.15` and `RTG vcfeval 3.13` ([Krusche et al.](https://doi.org/10.1038/s41587-019-0054-x)).
- **SV F1** scores variant detection at ≥50 bp using [Truvari](https://doi.org/10.1186/s13059-022-02840-6) benchmarking and refinement. Allele counts constrain matching; exact genotype and phase agreement are not required.
- **Switch error rate (SER)** is the fraction of consecutive pairs of retained, nonoverlapping marker observations within contigs that differ in parental label. We use `yak trioeval` with HG002 Q100 parental 31-mers; the evaluator filters and groups marker observations rather than counting every overlapping 31-mer.
- **Hamming error rate** is the fraction of markers that disagree with the majority parent of their output haplotype, pooling contigs within each output. The majority parent is chosen independently for each output.
- **Phase-block N50** is the block length at which the cumulative span of blocks, ordered longest first, reaches half the total span. We use the same [Merqury](https://doi.org/10.1186/s13059-020-02134-9) settings for every method, with blocks restricted to contigs.
- **Gene recovery.** We use [Immuannot](https://doi.org/10.1101/gr.278985.124) and one-to-one gene-copy matching, following [Mishra et al.](https://doi.org/10.64898/2026.11.15.766871). We report how many of the 71 Q100 copies meet ≥99.9% alignment identity, counting missing copies as failures. Alignment identity is the fraction of matching alignment columns, including substitutions and gaps in the denominator. The full-length criterion additionally requires a single alignment spanning both complete annotated gene sequences. We match gene copies independently of their output haplotype, so recovery does not assess phasing.
- **Recovery of both gene copies** uses the same pairing and ≥99.9% threshold. The denominator is 35 genes with one annotation on each Q100 haplotype, excluding HLA-DRB4, which has only one Q100 annotation.
- **Sequence quality value (QV)** estimates per-base error from canonical output 31-mers absent from both Q100 chromosome 6 haplotypes, using the [Merqury method](https://doi.org/10.1186/s13059-020-02134-9). It measures sequence accuracy, not completeness.
- **Runtime and peak memory** cover the inference, genotyping or assembly stages listed in Figure 7.

For gene recovery, phasing and QV, we evaluate the sequences returned by DipGenie v2, hifiasm and the Illumina-only DipGenie v1 runs. For HapCUT2 pipelines, we construct haplotype sequences from CHM13 and the phased variant calls. Phasing errors use only informative markers present in the output. Missing assembly sequence is not filled from the reference. We use Q100 chromosome 6 sequences to evaluate output extending beyond the MHC.

The [hifiasm paper](https://doi.org/10.1038/s41587-022-01261-x) reports a different Hamming measure, assigning the majority parent per contig rather than per output haplotype.

## Results

### Variant calling accuracy

Without Hi-C, we find higher SNP and SV F1 with DipGenie v2 than with hifiasm at 4×, 8× and 16×. Hifiasm did not return both haplotypes at 2×. With Hi-C, DipGenie v2 has higher SNP and SV F1 at 2×, 4× and 8×. These HiFi runs are below hifiasm’s usual minimum read depth (Figure 1).

With Illumina alone, DipGenie v2 has the highest SV F1 among the inference methods at every depth. Near-ties with hifiasm include 16× without Hi-C (0.9262 vs. 0.9259) and 16× with Hi-C (0.9627 vs. 0.9625).

At 32× and Total with Hi-C, hifiasm has higher SNP F1 than DipGenie v2 (0.9992 vs. 0.9855 and 0.9993 vs. 0.9863, respectively). Among inference pipelines, VG + HapCUT2 has the highest SNP F1 at 16× and above without Hi-C and at 32× and above with Hi-C; its SV F1 is similar to DipGenie v2’s at 32× with Hi-C (0.9265 vs. 0.9262).

DipGenie v2’s SV F1 rose from 0.9197 at 4× to 0.9627 at 8× with or without Hi-C. After Truvari refinement, the number of matched truth calls rose from 79 to 84 of 88, and false positives fell from four to two. We traced all five additional matches to one AT tandem repeat. We have not separated the effects of sequence inference and variant representation.

<!-- BEGIN GENERATED FIGURE 1 -->
[![SNP and SV F1 across read depths, with and without Hi-C](figures/mhc_accuracy.png)](figures/mhc_accuracy.svg)

**Figure 1. Variant calling accuracy.** We compare SNP F1 (left) and SV F1 (right) without Hi-C (top) and with Hi-C (bottom). Higher values indicate better accuracy. The inference methods use Illumina reads; hifiasm uses HiFi reads. Total uses all available reads for each input type and is not a matched-read-depth comparison. At 2× HiFi alone, hifiasm does not return both haplotypes, so F1 is marked NA.
<!-- END GENERATED FIGURE 1 -->

### Haplotype phasing

At Total, adding Hi-C reduces DipGenie v2’s Hamming error rate from 45.62% to 0.80%. With Hi-C, DipGenie v2 has the lowest switch and Hamming error rates among evaluable inference outputs at each depth (Figure 2). At Total with Hi-C, hifiasm has lower switch error rate (0.14% vs. 1.01%) and Hamming error rate (0.13% vs. 0.80%) than DipGenie v2.

<!-- BEGIN GENERATED FIGURE 2 -->
[![Switch and Hamming error rates across read depths](figures/mhc_phasing.png)](figures/mhc_phasing.svg)

**Figure 2. Phasing error.** We compare switch error rate (left) and Hamming error rate (right), without Hi-C (top) and with Hi-C (bottom). Both rates are percentages. Lower values indicate fewer errors. We evaluate Hamming error rate across each output haplotype. VG + HapCUT2 at 2× has no evaluable diploid phase assignment; hifiasm at 2× HiFi alone has no diploid output. We mark their unavailable phasing metrics NA.
<!-- END GENERATED FIGURE 2 -->

Adding Hi-C increases DipGenie v2’s phase-block N50 from 0.476 to 2.016 Mb at Total. At 32× with Hi-C, hifiasm has higher phase-block N50 than DipGenie v2 (3.703 vs. 2.384 Mb).

<!-- BEGIN GENERATED FIGURE 3 -->
[![Phase-block N50 across read depths, with and without Hi-C](figures/mhc_phase_block_n50.png)](figures/mhc_phase_block_n50.svg)

**Figure 3. Phase-block N50 without Hi-C (left) and with Hi-C (right).** We calculate N50 from phase blocks defined using parental-specific markers from the T2T HG002 Q100 v1.1 assembly, with the same Merqury parameters for every method. Higher values indicate longer phase blocks. N50 measures block length; Figure 2 separately reports switch and Hamming error rates.
<!-- END GENERATED FIGURE 3 -->

### Gene recovery

At 2× with Hi-C, DipGenie v2 recovers 69 of 71 gene copies at ≥99.9% alignment identity, compared with 14 for hifiasm. DipGenie v2 also recovers more copies at 4× and 8×. At Total with Hi-C, 66 of DipGenie v2’s 70 copies also meet the full-length criterion, compared with all 71 for hifiasm (Figure 4; Table 1).

**At Total with Hi-C, DipGenie v2 recovers paternal TAP2 over its full length at 99.8340% alignment identity.** All 71 annotated Q100 gene copies have aligned matches at ≥99.8% identity; 70 meet the primary ≥99.9% threshold used in the figures. We verified that the subgraph spanned by the 51 selected reference paths contains a walk spelling the complete 9,632-base Q100 sequence. The cause of the sequence differences remains undetermined.

<!-- BEGIN GENERATED FIGURE 4 -->
[![Recovery of individual gene copies and both copies of a gene, without and with Hi-C](figures/mhc_gene_recovery.png)](figures/mhc_gene_recovery.svg)

**Figure 4. Gene recovery without Hi-C (left) and with Hi-C (right).** The top row scores individual copies at ≥99.9% alignment identity; the middle row additionally requires an alignment spanning both entire annotated sequences. Both rows use all 71 annotated gene copies from the T2T HG002 Q100 v1.1 assembly. The bottom row counts a gene only when both assigned copies reach ≥99.9% identity, using the 35 genes with one maternal and one paternal Q100 annotation. HLA-DRB4 was annotated on only one Q100 haplotype and counts toward the per-copy results but not the two-copy comparison. Missing matches fail the relevant criterion. Matching is independent for each gene, so recovery does not establish assignment to the correct output haplotype or phase between genes. Full-length alignment is sensitive to annotation boundaries. The hifiasm 2× HiFi-only run has no diploid output and is marked NA.

**Table 1. Gene recovery at Total read depth with Hi-C.** Each alignment must have ≥99.9% identity. We report individual copies and genes for which both copies pass, applying the same matching and scoring procedure to every method. Total uses different available read depths for Illumina and HiFi.

| Method | Gene copies (out of 71) | Genes with both copies passing (out of 35) |
|---|---:|---:|
| `DipGenie v2` | 70/71 (98.59%) | 34/35 (97.14%) |
| `DipGenie v1 + HapCUT2` | 56/71 (78.87%) | 25/35 (71.43%) |
| `VG + HapCUT2` | 65/71 (91.55%) | 32/35 (91.43%) |
| `PanGenie + HapCUT2` | 66/71 (92.96%) | 31/35 (88.57%) |
| `hifiasm` | 71/71 (100.00%) | 35/35 (100.00%) |
<!-- END GENERATED FIGURE 4 -->

### Gene alignment identity

At 2× with Hi-C, DipGenie v2 recovers 59 copies at 100% alignment identity versus nine for hifiasm, which has no assigned alignment for 55 copies. At Total with Hi-C the counts are 61 and 71 (Figure 5).

<!-- BEGIN GENERATED FIGURE 5 -->
[![Gene alignment identity classes without and with Hi-C](figures/mhc_gene_identity.png)](figures/mhc_gene_identity.svg)

**Figure 5. Gene alignment identity without Hi-C (top) and with Hi-C (bottom).** Colors distinguish 100%, 99.9–<100% and <99.9% identity, plus no call. We follow [Mishra et al.](https://doi.org/10.64898/2026.11.15.766871) and combine their two classes below 99.9%. Columns show read depth; each bar partitions the 71 annotated Q100 gene copies. The horizontal axis gives percentages, while labels show counts for classes containing at least six copies. No call denotes a copy without an assigned alignment; NA denotes no diploid output. Identity describes aligned bases and does not require a full-length match; Figure 4 reports that additional criterion.
<!-- END GENERATED FIGURE 5 -->

### Sequence quality value

At 2×, DipGenie v2 reaches QV 42.97 without Hi-C and 43.92 with Hi-C. Hifiasm first exceeds these values at 16× in the corresponding input conditions. DipGenie v2 at 8× is within one QV point of hifiasm at 16×, below hifiasm’s usual minimum read depth. QV evaluates the returned sequence, not completeness (Figure 6).

<!-- BEGIN GENERATED FIGURE 6 -->
[![Sequence QV across read depths, with and without Hi-C](figures/mhc_qv.png)](figures/mhc_qv.svg)

**Figure 6. Sequence quality value (QV) without Hi-C (left) and with Hi-C (right).** We estimate QV using canonical 31-mers from both maternal and paternal chromosome 6 sequences of the T2T HG002 Q100 v1.1 assembly as the benchmark for every method and depth. We count output k-mer occurrences absent from both benchmark haplotypes and combine the counts across both outputs before calculating QV. Higher QV indicates a lower estimated sequence error rate. Completeness and phasing are evaluated separately. The hifiasm 2× HiFi-only run has no diploid output and is marked NA.
<!-- END GENERATED FIGURE 6 -->

### Processing time and peak memory

At Total with Hi-C, DipGenie v2 takes 207.95 seconds with a peak memory usage of 4.98 GiB, compared with 16.98 seconds and 1.01 GiB for hifiasm. Figure 7 excludes external variant calling and HapCUT2.

<!-- BEGIN GENERATED FIGURE 7 -->
[![Processing time and peak memory across read depths, without and with Hi-C](figures/mhc_runtime.png)](figures/mhc_runtime.svg)

**Figure 7. Processing time and peak memory without Hi-C (left) and with Hi-C (right).** We show wall-clock time in seconds (top) and peak resident set size in GiB (bottom), both on logarithmic scales. We measure joint inference for DipGenie, k-mer counting and haplotype sampling for VG, genotyping for PanGenie, or assembly for hifiasm, using 64 physical cores. For sequential stages, we sum elapsed times and take the maximum peak RSS. External alignment, PAV calling, HapCUT2 phasing, panel construction, reference indexing, read preparation and evaluation are excluded. The Hi-C pipelines reuse the Illumina-only inference/genotyping runs for DipGenie v1, VG and PanGenie. Hatched bars mark hifiasm's 2× HiFi run without diploid output. These measurements describe the specified stages, not the complete pipelines.
<!-- END GENERATED FIGURE 7 -->

## Conclusion

Our comparison shows progress towards de novo assembly quality in the HG002 MHC: DipGenie v2 achieves similar SV F1 at 32× with Hi-C and recovers nearly all annotated gene copies at Total with Hi-C. Hifiasm retains higher SNP F1, higher QV and lower phasing error at these read depths. Extending inference to alleles absent from the reference panel and improving long-range phasing remain important directions; evaluation in additional samples is needed to establish how broadly these results apply.

## Reproducibility

The [MHC scripts](../expts/MHC/README.md) reproduce the benchmark. [data.zip](../expts/MHC/data.zip) contains read IDs, software versions and results.

