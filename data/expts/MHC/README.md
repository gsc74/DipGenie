# HG002 MHC experiment

These scripts reproduce the experiment described in [`mhc_perf.md`](../../docs/mhc_perf.md). All inference pipelines receive the same underlying panel of 108 MHC haplotypes from the [Zenodo dataset](https://zenodo.org/records/24690644), excluding HG002, together with CHM13 as the coordinate reference. `DipGenie v2` receives the full 109-path graph and internally selects **51 paths**, with **R=18**. `DipGenie v1` retains **all 109 paths** in its VCF-derived DAG, with **R=10**. Outputs belong in an external working directory, not in this repository.

The comparison includes DipGenie v2, DipGenie v1, VG + HapCUT2, PanGenie + HapCUT2, and hifiasm. The four inference pipelines use identical Illumina subsets at each depth; hifiasm uses HiFi reads and no reference panel. Each method is evaluated with and without Hi-C, using the same Hi-C subset at a given depth. The 60 method–input–depth combinations yield 59 complete accuracy comparisons; hifiasm does not return both haplotypes with 2× HiFi alone. The workflow contains no short-read de novo assembly jobs. Supporting data are bundled in [data.zip](data.zip); the scripts read the archive directly.

## Configuration and software

Copy [`config.example.sh`](config.example.sh) outside the repository, fill in the tool and data paths, and export its absolute path as `CONFIG`. Set `REPO` to this checkout and `WORK` to a new directory. We run the main inference and assembly commands using 64 physical cores of an Intel® Xeon® Platinum 8592+ CPU with 512 GB of memory. The table below lists the software used; source revisions and binary checksums are retained in the archive where available.

```bash
export CONFIG=/absolute/path/mhc-config.sh
set -a
source "$CONFIG"
set +a
```

| Tool | Version / commit | Description |
|---|---|---|
| `DipGenie v2` | v2.0; `b3455553783f` | Joint diploid inference with native phasing |
| `DipGenie v1` | v1.0; `1bc7f6fc4d27` | Diploid inference on the VCF-derived DAG |
| `VG` | 1.78.0 | Graph indexing and haplotype sampling |
| `PanGenie` | 4.2.2 | Panel-based genotyping |
| `HapCUT2` | 1.3.4 | External phasing from Illumina and Hi-C fragments |
| `hifiasm` | 0.25.0-r726; `ec9a8b222d14` | Regional HiFi assembly, with or without Hi-C |
| `PGGB` | 0.7.4 | Pangenome graph construction |
| `KMC` | 3.2.4 | Read k-mer counting for VG and sequence QV evaluation |
| `BWA-MEM2` | 2.3 | Read alignment for external phasing |
| `minimap2` | 2.31-r1302 | Read, assembly and gene alignment |
| `Immuannot` | `31362c370123`; Data-2024Feb02 | Annotation of the 39 benchmark MHC genes |
| `samtools` | 1.23 | Alignment processing and indexing |
| `bcftools` | 1.25 | VCF processing and haplotype consensus |
| `PAV` | 2.4.6; `88df4dbfa598` | Variant calling from inferred or assembled haplotypes |
| `hap.py` | 0.3.15 | Genotype-aware small-variant evaluation |
| `RTG` | 3.13 | Variant comparison with vcfeval |
| `Truvari` | 5.5.0 | Structural variant matching and refinement |
| `MAFFT` | 7.526 | Alignment during Truvari refinement |
| `yak` | r93; `ef033d720e22` | Sequence-based switch error evaluation |
| `Merqury` | `88f37c0f4dbb` | Phase-block construction from parental markers |
| `meryl` | 1.4.1 | Parental-marker counting and lookup |

PAV uses the unmodified upstream workflow with Python 3.11, Snakemake 8.20.3 and pandas 1.5.3 in a separate environment. Set `PAV_HOME` and `PAV_PYTHON` accordingly. Set `MERQURY` to its checkout and `MERYL_DIR` to the directory containing `meryl` and `meryl-lookup`; Merqury also requires Java.

Build hifiasm at the revision above and set `HIFIASM` to its executable. We use `-f0 -t64` for regional HiFi input and supply the matched Hi-C pairs through `--h1` and `--h2` when applicable. DipGenie v1 uses its default `-a0` dynamic program; `-H` affects its integer-programming branch only.

The v2 release normally selects at most 51 panel paths. The supplied patch exposes the existing cap as `--top-h`, so the reproduction command can state `--top-h 51` explicitly. The measured primary v2 runs use the equivalent default selection in the original release. Build an isolated binary with the explicit option using:

```bash
bash "$REPO/data/expts/MHC/04_dipgenie/build_all_panel.sh"
```

The source patch changes the CLI, passes the chosen cap to the existing selection routine, and records retained path names. It does not change the objective or search algorithm. The local experiment used the equivalent v2 release source identified in the archived software provenance; the public source revision differs only in the version banner.

## Download and prepare the panel

```bash
bash "$REPO/data/expts/MHC/01_download/download.sh" --reads
bash "$REPO/data/expts/MHC/02_panel/prepare.sh"
bash "$REPO/data/expts/MHC/02_panel/graph.sh"
bash "$REPO/data/expts/MHC/02_panel/indexes.sh"
bash "$REPO/data/expts/MHC/02_panel/v1_graph.sh"
```

`--reads` downloads the whole-genome Illumina and Hi-C inputs and the HG002 Revio run **SRR34290934**, reusing existing read files specified in the configuration. Omit `--reads` if all configured read files already exist and only panel/reference downloads are needed. SRR11321732 and SRR34290934 are exported with `fasterq-dump`, preserving the SRA read identifiers used for deterministic sampling. Downloads require substantial disk space, including temporary SRA extraction space. The download script reads URLs and checksums from the bundled source manifest.

PGGB is run with `-n 109 -p 98 -s 5000 -t 64 -v`. We validate every reconstructed path against its source assembly. VG and v2 use the cyclic graph. PanGenie uses the graph-derived VCF, with 58,915 nonoverlapping phased records. The VCF audit reconstructs all 108 sample haplotypes independently. The v1 converter builds a forward DAG directly from these same records and validates all 109 spelled sequences, including CHM13. Each label has at most 30 bases.

The initial VG/GBWT conversion tested locally did not preserve all VCF haplotype sequences exactly. It is not used for the v1 results. [`vcf_dag.py`](02_panel/vcf_dag.py) is the sequence-checked converter used by this package. The 30-base label limit follows the `gfa2gbwt -m 30` setting in [v1's VCF converter](https://github.com/gsc74/DipGenie/blob/1bc7f6fc4d27517ec94a28c140b9bd4e48a5ace6/vcf2gfa.py).

## Reconstruct the exact read subsets

```bash
bash "$REPO/data/expts/MHC/03_reads/prepare_reads.sh"
bash "$REPO/data/expts/MHC/03_reads/prepare_hifi.sh"
```

The Illumina and Hi-C membership files contain read identifiers and the first depth at which each pair appears. Both mates, sequences, qualities, and order are checked against the bundled read checksums. Canonical output headers append `/1` and `/2`; the biological read records are unchanged. The Illumina cohort has 639,769 pairs, including 2,981 additional pairs retained by the earlier input-only regional recovery procedure. All compared Illumina methods receive exactly the same subsets. This cohort was frozen before the present comparisons; no truth genotype or result-based selection is performed here.

For each read type, the subsets are nested: every lower-depth subset is contained in each higher-depth subset. The HG002 NovaSeq Hi-C reads (rep1/run2) come from the HPRC dataset described by [Jarvis et al.](https://doi.org/10.1038/s41586-022-05325-5); the bundled source manifest identifies the exact paired files.

The archived read-selection provenance records the recovery thresholds and its separate 47-path MHC panel, which excludes HG002. The published membership files reproduce the frozen cohort directly; the experiment does not rerun or tune regional selection against the new results.

Hi-C depth uses aligned bases within the MHC, whereas Illumina and HiFi depth use input bases. All depths divide by the haploid MHC reference length. Exact achieved depths are recorded rather than assumed from the labels. HiFi extraction maps the complete SRA run to whole CHM13 and keeps full reads whose primary alignments overlap the MHC. Nested seed-42 prefixes are selected by their total bases. Regional assemblies can therefore extend slightly beyond the MHC boundaries.

The [hifiasm FAQ](https://hifiasm.readthedocs.io/en/latest/faq.html#what-is-the-minimum-read-coverage-required-for-hifiasm) gives a usual minimum HiFi read depth of 13× per haplotype, approximately 26× under our depth definition. We retain the 2×–16× runs as comparisons at matched nominal depths below that guidance. The runs use `-f0 -t64` and otherwise default assembly settings, without tuning for low depth. We evaluate `*.bp.hap*.p_ctg.gfa` for HiFi alone and `*.hic.hap*.p_ctg.gfa` with Hi-C. HiFi-only output is not fully phased, as described in the [hifiasm paper](https://doi.org/10.1038/s41587-022-01261-x).

External BWA alignments use the downloaded CHM13 reference without the EBV decoy. PAV and HiFi extraction use the CHM13 evaluation reference with `chrEBV`. All autosomes, including chromosome 6, and chromosome X are sequence-identical. The evaluation reference masks 2,795,540 bases on chromosome Y and uses a different mitochondrial reference sequence. These differences do not change the MHC coordinate sequence; the scripts preserve the specified reference for each processing step. Truth comparison and reference coverage use the same CHM13 chromosome 6 coordinates throughout.

## Verify parameters before running

```bash
python3 "$REPO/data/expts/MHC/04_dipgenie/recombination_bound.py" --haplotypes 51
python3 "$REPO/data/expts/MHC/04_dipgenie/recombination_bound.py" --haplotypes 109
bash "$REPO/data/expts/MHC/preflight.sh"
```

The bound uses $L=4,920,303$, $N_e=5,000$, the MHC rate $0.46$ cM/Mbp, and each method's retained panel size. It is **twice the ceiling of the per-haplotype expectation**: 8.701795 for 51 paths gives `-R 18` for v2, while 4.114814 for 109 paths gives `-R 10` for v1. The configuration uses separate `R_V2` and `R_V1` variables to prevent applying one bound to both tools. The preflight verifies these settings, graph and VCF domains, read checksums, truth regions, and binaries. It writes `WORK/PREFLIGHT.json`. Use a new output directory if any input or inference setting changes.

## Run inference and assembly

Run the following for each depth in `2x 4x 8x 16x 32x Total` on a 64-core compute node:

```bash
depth=8x
for method in DipGenie-v2 DipGenie-v1; do
  bash "$REPO/data/expts/MHC/04_dipgenie/run.sh" "$method" SR "$depth"
  bash "$REPO/data/expts/MHC/04_dipgenie/run.sh" "$method" mixed "$depth"
done
for method in VG PanGenie; do
  bash "$REPO/data/expts/MHC/05_baselines/run.sh" "$method" SR "$depth"
  bash "$REPO/data/expts/MHC/05_baselines/run.sh" "$method" mixed "$depth"
done
bash "$REPO/data/expts/MHC/07_assembly/run.sh" "$depth"
```

The inference wrappers also call variants and evaluate them. `mixed` means Illumina + Hi-C. The external-phasing pipelines reuse their SR genotypes; v2 performs a separate mixed-input inference. Every external phasing step checks that the genotype multiset is unchanged. The assembly wrapper runs only hifiasm, with HiFi and HiFi + Hi-C. An absent diploid output or a failed tool is recorded explicitly.

PAV 2.4.6 cannot produce a diploid callset when a haplotype has no retained alignments. We recognize that outcome from its error log and empty alignment table, report variant calling accuracy as unavailable, and retain the native sequence metrics. If a completed Truvari comparison has zero true positives against nonempty truth, the report gives F1 zero and retains Truvari's original null field in the raw summary. We also account explicitly for truth SNPs that `vcfeval` marks not assessed; input truth files and BED regions remain fixed.

On the local Slurm cluster, jobs are named `download_qwen` and use the EMR partition. Concurrency is capped at eight nodes. Each depth has separate output paths, command logs, input receipts, elapsed time, and peak RSS. The primary comparison uses v2 with 51 selected paths/R=18 and v1 with 109 paths/R=10. Results for the alternative v2 configuration with all 109 paths/R=10 are retained in the supporting data.

## Evaluation and reported figures

PAV calls and native PanGenie calls are evaluated against the same Q100-derived GIAB v5.0q MHC truth and corresponding BED regions. The small-variant evaluator is shared with [`Chromosome_1`](../Chromosome_1/06_evaluation/evaluate.py). Query alleles longer than 10 kb are filtered only for hap.py, while SV evaluation retains the full query. Truvari uses `bench --pick ac --passonly -r 2000 -C 5000` and `refine --align mafft --use-original-vcfs`. F1 is measured before external phasing; phase is evaluated afterward.

For the assembly comparison, missing sequence is not imputed from CHM13. We report native contig N50, fixed-length NG50, aligned MHC reference coverage, and Merqury phase-block N50/NG50. Q100 v1.1 chromosome 6 maternal and paternal hap-mers are used only for evaluation. The Merqury parameters are 100 short-range switches in 20,000 bases, with blocks restricted to contigs. Additional GIAB-masked phasing metrics and the sequence-based metrics used in the figures are kept separate. Hamming error follows the manuscript: we pool yak’s paternal and maternal marker counts across all contigs of each output haplotype and count observations from its minority parent. We divide the summed minority-parent counts by the total marker count across both haplotypes. SER uses yak’s switch counts within contigs.

Read [`mhc_perf.md`](../../docs/mhc_perf.md) for the results and interpretation. Machine-readable result tables retain the evaluators' reported precision, numerators, denominators, and run provenance. A missing result is not reported as zero accuracy or zero phasing error.

For sequence QV, SER and Hamming error rate, we use the maternal and paternal chromosome 6 assemblies of HG002 Q100 v1.1 as the benchmark. QV uses the union of their canonical 31-mers; SER and Hamming error rate use haplotype-specific markers. We count occurrences of output k-mers absent from both truth haplotypes and sum the absent and total counts across both outputs. We then apply the [Merqury QV formula](https://doi.org/10.1186/s13059-020-02134-9) using exact KMC counts. Using chromosome 6 supplies benchmark k-mers for assembled sequence extending beyond the MHC boundaries. The evaluator verifies the truth and output FASTA checksums and count totals. QV estimates sequence accuracy; completeness and phasing are evaluated separately.

Compute gene recovery and QV, then refresh the figures after all inference and assembly runs finish:

```bash
bash "$REPO/data/expts/MHC/06_evaluation/genes.sh"
bash "$REPO/data/expts/MHC/06_evaluation/qv.sh"
bash "$REPO/data/expts/MHC/06_evaluation/report.sh"
```

The gene evaluation follows the 39-gene set and annotation/alignment commands in [Mishra et al., Supplementary Table S8](https://doi.org/10.64898/2026.11.15.766871). `genes.sh` downloads [Immuannot](https://github.com/YingZhou001/Immuannot/tree/31362c370123f6706a04ffdda6a3bf0c108328e0) and its [Data-2024Feb02 reference data](https://zenodo.org/records/10948964), verifies the archive checksum, and annotates each haplotype separately. The downloaded metadata contains two missing tab separators in the curated HLA-DRB3 record, which can cause the GTF writer to fail. The preparation step restores that record from the pinned repository’s own `DRB3.ele.csv`; all field values and allele sequences remain unchanged. The evaluator rejects internal Python errors even when the upstream wrapper returns success. It evaluates the same FASTAs as QV against the same Q100 parents. The annotations contain 35 maternal and 36 paternal copies; three of the 39 genes are absent from both Q100 haplotypes and contribute no copies to the denominator. The gene set includes pseudogenes; the evaluation measures sequence recovery, not gene function.

We align each predicted genomic gene sequence to each true copy of the same gene with `minimap2 -x asm20 -c --eqx --cs --secondary=no -t 1`. We retain the longest alignment for a sequence pair and choose a one-to-one pairing of copies that maximizes summed alignment identity. Equal-identity pairings prefer more full-length alignments, then a greater aligned fraction of the truth sequences. We use exact fractions for these comparisons. The archive retains per-gene identities, alignment lengths, coordinates, CIGAR strings and missing calls, together with the original GTF annotations and PAF alignments. All 71 truth sequences recover themselves over their full lengths at 100% identity with these parameters.

The top row of the gene-recovery figure reports the percentage of the 71 copies with alignment identity ≥99.9%, as in the published comparison. The middle row additionally requires a single alignment spanning both entire annotated gene sequences. This full-length criterion is sensitive to annotation-boundary differences; failure does not establish that gene sequence is missing. Missing copies remain in the denominator; an absent diploid output is NA.

The bottom row reports an additional gene-level criterion: both distinct copies in the same one-to-one assignment must reach ≥99.9% identity. Its denominator is the 35 genes with one maternal and one paternal Q100 annotation. The singleton HLA-DRB4 annotation is excluded only from this denominator. A missing or below-threshold copy causes the gene to fail. Matching pools annotations from both output FASTAs and does not require the two assigned copies to lie in different FASTAs. Both recovery metrics assess gene sequence content; assignment to output haplotypes and phase between genes are evaluated separately by the phasing metrics.

`test_genes.py` checks clipping, gaps, thresholds, copy matching and the requirement that both copies pass. `genes.json` retains the original per-copy summaries and the additional `paired_summary` for every run; the scoring commands regenerate both. `genes.py annotate --shard i --shards n` supports parallel annotation; use the same preparation arguments and a distinct shard index for each worker. The local run limits evaluation to eight EMR nodes with job name `download_qwen`.

The alignment-identity figure separates 100%, 99.9–<100%, <99.9% and no call, combining the two lower-identity classes in Mishra et al. Each bar partitions the 71 truth copies; no call means no assigned alignment, not zero identity. The plotted percentages are fractions of gene copies in each class, not average alignment identity. Original class counts and individual alignments remain in `data.zip`.

The optional `python 06_evaluation/test_qv.py` check compares KMC results with direct canonical k-mer enumeration on small FASTAs. It covers both truth haplotypes, repeated k-mers, reverse complements, ambiguous bases and empty denominators.

The QV command builds the fixed Q100 database once in `qv-q100`, scores each depth, and saves the combined results. It uses the Q100 chromosome 6 FASTAs already extracted for phasing; `Q100_MATERNAL` and `Q100_PATERNAL` can point to existing copies. Set `KMC` and `KMC_TOOLS` to the KMC 3.2.4 executables. The report command validates the results, exports measured runtime and peak RSS, and generates seven figures: SNP/SV F1, switch/Hamming error rates, phase-block N50, gene recovery, gene alignment identity, QV, and processing time with peak memory. Runtime and memory use powers of ten on their logarithmic axes; QV is already Phred-scaled and uses a linear axis. The command updates the article and packages the numerical results in the archive. Figures use sequence-based phasing metrics for every method; the supporting data also retain GIAB-masked scores and additional contiguity metrics. Plotting requires Python with Matplotlib and NumPy.

Runtime is elapsed wall-clock time from the main inference, genotyping or assembly commands, including KMC counting for VG. Peak memory is the maximum resident set size (RSS) recorded by GNU time for the same commands. For sequential stages, we sum elapsed times and take the maximum peak RSS. Linux GNU time reports RSS in KiB; we divide by 2²⁰ to obtain GiB. Both measurements exclude external alignment, PAV calling, HapCUT2, panel construction, reference indexing, read preparation and evaluation. Native DipGenie phasing and hifiasm phasing are included in their core commands. The Hi-C pipelines reuse the SR inference/genotyping output for DipGenie v1, VG and PanGenie. We retain each resource log and its checksum in `data.zip`, with parsed values in `results/runtime.json` and raw logs under `results/resource_logs`. These measurements describe the specified stages, not the complete pipelines. `test_resources.py` checks parsing, unit conversion and aggregation across stages.

To redraw the figures from the archive without running experiments:

```bash
python3 "$REPO/data/expts/MHC/06_evaluation/redraw.py"
```

Review the interpretation against the completed results before publishing.

After all runs finish, check the exported scores against their numerators and denominators:

```bash
"$PYTHON" "$REPO/data/expts/MHC/06_evaluation/verify.py" --input "$WORK/results/benchmark.json"
```

The check also verifies identical truth-file checksums across comparisons, unchanged genotype scores after external phasing, and complete sequence metrics for successful runs. Explicit unavailable outcomes are retained; pending work fails this final check.

Exploratory short-read assembly comparisons were removed from the primary workflow and report after evaluation. Their completed results remain in the supporting data and are excluded from the primary comparison.
