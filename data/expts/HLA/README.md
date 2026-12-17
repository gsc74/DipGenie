# HG002 HLA typing: reproduction scripts

These scripts reproduce the six-gene comparison in [hla_perf.md](../../docs/hla_perf.md). We evaluate HLA-A, HLA-B, HLA-C, HLA-DRB1, HLA-DQA1 and HLA-DQB1 at 2×, 4×, 8×, 16×, 32× and Total read depth, without Hi-C. DipGenie v2 infers MHC haplotypes from Illumina reads and a pangenome graph, while hifiasm assembles MHC HiFi reads. Immuannot assigns HLA allele names to both sets of sequences. COSIGT selects a diploid pair from a locus-specific pangenome graph, with Immuannot supplying allele names. SpecHLA and T1K analyze the Illumina reads directly; FuFiHLA analyzes the HiFi reads.

## Reproduce the reported scores and figures

`hla_data.zip` contains the Q100 gene sequences and annotations, native reconstructed outputs and allele calls, stage resource logs, reference-group mapping and expected scores. It contains no sequencing reads. With Python 3.11+, Matplotlib and NumPy:

```bash
python3 data/expts/HLA/test_scoring.py
python3 data/expts/HLA/redraw.py
```

The second command verifies archived checksums, recomputes all 36 conditions from native outputs and checks the per-gene scores and resource totals against the audited results. It regenerates the three PNG/SVG figures in `data/docs/hla_perf.md`. Use `--output-dir` and `--site-figures` to select different destinations. To inspect the full results, add `--results /path/to/evaluation.json`; generated files belong outside the source tree.

## Inputs and software

Copy `config.example.sh` outside the repository, set its paths, and export `HLA_CONFIG`. `MHC_WORK` contains MHC-extracted reads, reconstructed FASTA files and the inference/assembly resource logs:

| Directory under `MHC_WORK` | Required input |
|---|---|
| `reads/SR/<depth>/` | Illumina mates `R1.fastq` and `R2.fastq` |
| `reads/HiFi-SRR34290934/<depth>/` | HiFi reads `HG002.fastq.gz` |
| `runs/SR/<depth>/DipGenie-v2/` | `hap1.fa`, `hap2.fa` and `inference.resources.txt` |
| `denovo/runs/HiFi/<depth>/hifiasm/` | `hap1.fa`, `hap2.fa` and `assembly.resources.txt` |

Use the shared [read-preparation](../MHC/03_reads), [DipGenie inference](../MHC/04_dipgenie) and [HiFi assembly](../MHC/07_assembly/run.sh) scripts to prepare these inputs. DipGenie v2 uses a cyclic graph of 108 reference haplotypes plus CHM13, selects 51 paths and uses R = 18. Hifiasm receives regional HiFi reads with `-f0 -t64` and no Hi-C. The HLA workflow starts from the prepared regional files and does not download or process whole-genome reads.

```bash
export HLA_CONFIG=/path/to/hla-config.sh
bash data/expts/HLA/setup.sh
bash data/expts/HLA/prepare_references.sh
bash data/expts/HLA/cosigt.sh install
bash data/expts/HLA/cosigt.sh prepare
python3 data/expts/HLA/preflight.py --mhc-work /path/to/mhc-inputs-and-reconstructions
```

The preflight checks every regional read record against the archived fingerprints. It ignores only mate suffixes `/1` and `/2` and FASTQ header comments; read identifiers, sequences, qualities and order must match.

COSIGT additionally uses `panel/panel.109.fa` and its FASTA index, plus `panel/reference.fa` and its index, under `MHC_WORK`. Its preparation step annotates CHM13 with Immuannot, defines each gene interval with 5 kb flanks, and applies COSIGT's `impg refine` procedure before constructing the locus graphs. Boundary refinement uses only the reference panel and retains all 109 candidates at each locus. The initial and refined coordinates are archived. The 108 non-HG002 haplotypes are supplied as assemblies; COSIGT adds CHM13 separately, avoiding a duplicated reference. The workflow commit is `4b345e6c17c46665913e26c74069e03b76890ba1`, with COSIGT 0.2. PGGB 0.7.4 has its own environment because it requires ODGI 0.9.2, while the downstream COSIGT steps use ODGI 0.9.3. The native `impg` 0.3.3 command omits the later workflow's unsupported `--blacklist-bed` option because no blacklist is supplied. We use GFainject 0.2.1, matching the upstream container, because the workflow requires its SAM input option. All exact environment specifications are included in `hla_data.zip`. Reference preparation is performed once before the six read-depth runs.

The tool environments use the exact Linux package builds from the benchmark. T1K is built at commit `9f09f4dccee4e7501b98a4e822943c0fb26a4e25`. SpecHLA 1.0.14 requires FreeBayes 1.3.2; a separate environment supplies that executable while retaining SpecHLA's Python environment. FuFiHLA is version 0.2.4. We use Immuannot (`31362c370123f6706a04ffdda6a3bf0c108328e0`) with its `Data-2024Feb02` reference. The [reference-preparation code](../MHC/06_evaluation/genes.sh) restores two missing tab separators in the curated HLA-DRB3 metadata record using the pinned repository’s `DRB3.ele.csv`, without changing allele sequences.

We use IPD-IMGT/HLA 3.55.0 for T1K and SpecHLA allele annotation, matching Immuannot. SpecHLA's upstream database-renewal procedure is pinned to commit `360a3471f97e6e8abc5e02d55e8cda67edbd16d6`; only its download and output paths are changed. Its mapping scaffold and population-frequency resources remain bundled. FuFiHLA retains its native 3.59.0 references because its custom-reference option does not replace every internal annotation reference. These are not identical complete databases. The reference alleles named by the Q100 annotations have matching sequences in the compared releases.

## Run the HLA pipelines

For example, at 8×:

```bash
for method in DipGenie-v2 cosigt spechla t1k fufihla hifiasm; do
  bash data/expts/HLA/run.sh "$method" 8x
done
```

Repeat for `2x 4x 8x 16x 32x Total`. For DipGenie v2 and hifiasm, `run.sh` runs and times Immuannot on the supplied FASTA files. Pipeline totals combine these annotation measurements with the supplied inference or assembly logs. COSIGT aligns the regional Illumina reads to CHM13, runs the native genotyping workflow and annotates the selected locus sequences with Immuannot. Its timing includes the initial read alignment, genotyping, sequence extraction and annotation. SpecHLA, T1K and FuFiHLA receive the regional reads listed above. Each condition has separate outputs, commands, logs, exit status, elapsed time and peak RSS. Completed outputs are never overwritten. FuFiHLA's native 2× failure is retained, not repaired by changing inference thresholds.

On the EMR Slurm cluster, `bash data/expts/HLA/submit.sh` submits 36 tasks with job name `download_qwen`, 64 physical cores per task and a maximum of eight concurrent nodes. Do not use the sequential example and the Slurm submission for the same output directory.

After all conditions finish:

```bash
python3 data/expts/HLA/collect.py \
  --work /path/to/hla-study --mhc-work /path/to/mhc-inputs-and-reconstructions
```

If COSIGT was run outside the default `$HLA_WORK/cosigt` directory, supply `--cosigt-work /path/to/cosigt-study`.

This writes `evaluation.json` in the experiment directory using the same scoring functions as the archived comparison. Resource measurements from new runs can differ; the archived scores and times are not silently replaced.

## Evaluation rules

- We use transcript consensus calls from the T2T HG002 Q100 v1.1 assemblies, not the nearest reference-allele name. Two- and three-field typing evaluate 12 copies. Four-field typing evaluates the same 11 resolved truth copies for every supporting method; paternal HLA-DRB1 is `04:02:01:new` in the Q100 annotation.
- Predictions and truth are matched one-to-one within each gene. Missing and unresolved calls remain in the denominator. Ambiguous alternatives are correct only if they agree at the evaluated resolution. Truth-compatible ambiguity counts are retained separately and are not typing accuracy.
- T1K calls with quality at most zero are excluded, following its documentation. Its secondary-allele column and full-field representative-allele file are not treated as additional genotypes. A single reported allele is not duplicated to fill a missing slot.
- Exact recovery requires the complete Q100 gene string with no differences or ambiguous bases, in either orientation. Both-copy recovery requires nonoverlapping output intervals. All 12 sequences are evaluated, including paternal HLA-DRB1. T1K is excluded because it does not reconstruct gene sequences. For COSIGT, the gene-to-contig mapping limits both allele calls and exact sequence matches to the two haplotypes selected for that gene; neighboring genes in their flanks cannot supply extra predictions.
- G-group comparisons are separate from field-based typing. The common mapping uses 3.55.0. SpecHLA's independently computed native G-group calls are also retained.
- The 2× hifiasm run returns an empty second haplotype. We score its available output and keep missing truth copies in the denominator. FuFiHLA's 2× failure is reported as Failed, not a successful zero-accuracy run.
- Total runtime includes Immuannot where applicable. We sum sequential stage times and take the maximum RSS, dividing Linux GNU time's KiB by 2²⁰ for GiB. Reference preparation and regional read extraction are excluded. Genome reconstruction and targeted HLA typing perform different computational workloads.

The benchmark uses one individual and six genes. It measures allele identification and sequence recovery, not phase between genes or clinical typing performance. Total read depths differ between Illumina and HiFi; the article's main comparison uses the lower matched nominal depths.
