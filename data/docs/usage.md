# Usage

Build instructions and a quick start are in the [README](../../README.md).

## Input

- A sequence-labelled GFA (v1.1) with panel haplotypes as `P` or `W` (PanSN `sample#hap#contig`) lines and zero-overlap links; acyclic or cyclic. `--REF` names the reference path or sample prefix. Fragments of one haplotype in a component are joined by single-base `N` vertices; components without a `--REF` path are skipped.
- A phased, non-overlapping, sequence-resolved panel VCF and its reference FASTA. Symbolic alleles and overlapping records must be resolved during panel preparation.
- A saved graph index. The complete reference is stored in the index; no separate reference argument is needed for inference or dipcall calling.

We recommend building an index before inference:

```bash
./DipGenie --gfa panel.gfa --REF CHM13#0 --write-index panel.gindex
./DipGenie --vcf panel.vcf.gz --reference reference.fa --write-index panel.gindex
```

These are alternative commands; choose a new index directory for each panel. The index stores graph shards and reference sequences.

## Inference

Short reads:

```bash
./DipGenie --gindex panel.gindex --sr -r1 SR.R1.fastq.gz -r2 SR.R2.fastq.gz -t8 -R18 --out run
```

Hi-C:

```bash
./DipGenie --gindex panel.gindex --hic -h1 HiC.R1.fastq.gz -h2 HiC.R2.fastq.gz -t8 -R18 --out run
```

Short reads and Hi-C:

```bash
./DipGenie --gindex panel.gindex --sr -r1 SR.R1.fastq.gz -r2 SR.R2.fastq.gz --hic -h1 HiC.R1.fastq.gz -h2 HiC.R2.fastq.gz -t8 -R18 --out run
```

Long-read modes are not supported.

## Options

| Option | Meaning |
|---|---|
| `--out DIR` | New output directory |
| `-t N` | Threads (default 1) |
| `-R N` | Recombination budget per component, shared by both haplotypes (default 18) |
| `-R auto` | R per chromosome from the built-in human rates |
| `--R-tsv FILE` | R per chromosome from `name<TAB>cM/Mb` |
| `--ne N` | Ne for `-R auto` / `--R-tsv` (default 9809) |
| `--top-h N` | Panel paths kept per component, including the reference (default 101; 0 = all) |
| `--lambda X` | Linkage score weight, e.g. `0.5` (default 1; 0 removes read-pair and Hi-C linkage). Fractions such as `1/2` also work. |
| `--sample NAME` | Sample name in FASTA and VCF (default `SAMPLE`) |
| `--output-vcf FILE` | Also write phased calls (`.vcf` or `.vcf.gz`) |
| `--dump-gfa FILE` | Write the input graph after joining broken paths |

## Choosing `-R`

R = 2·round(E[R]), E[R] = (L − 1)(H − 1)/H · (1 − exp(−4·Ne·r/H)) (Li–Stephens), with chromosome length L, H = `--top-h`, Ne = 9,809 ([Park 2011](https://doi.org/10.1017/S0016672310000558): 622–10,437) and rate r per bp. A [helper script](../../scripts/compute_R.py) computes it:

```bash
python3 scripts/compute_R.py --length 248387328 --rate 1.12e-8    # CHM13 chr1: 2140
```

`-R auto` and `--R-tsv` do this for every component, matching the rate by component name or its last PanSN field (`CHM13#0#chr1` → `chr1`). The built-in rates are Table 1 of [Jensen-Seaman et al. 2004](https://doi.org/10.1101/gr.1970304) (chr1–22, chrX; [rate table](../../test/human_recomb_rate.tsv)); chrY gets R = 0. An [MHC rate file](../../test/MHC_recomb_rate.tsv) gives the MHC rate (0.46 cM/Mb, [Sun et al. 2022](https://doi.org/10.1016/j.jgg.2022.03.006)), i.e. `-R 18`. The chosen R is in `run.tsv`.

## Reads

Paired FASTQ (plain or gzipped), one file per mate, same order; mate names may end in `/1`, `/2`. Reads are at most 1,024 bp.

DipGenie places paired reads on the graph itself; no read mapper, SAM/BAM or
contact file is needed.

Both mates must be in matching order and have matching molecule identifiers. FASTQ sequences and qualities are preserved. Two read inputs are supported:

- **One component** (e.g. a single-chromosome panel): supply reads already restricted to that chromosome; they are used as given, without binning.
- **Several components** (e.g. a whole-genome panel): supply all reads. The index stores the complete reference sequence of every component, and both mates are localized against one combined index of these references. Within-component pairs enter that component's bin; cross-component and unassigned pairs are retained separately and are not used as within-component phase links. Components with no assigned pairs are reported as `NO_READ_PAIRS`, not fabricated haplotypes.

No external reference or read mapper is needed in either case.

## FASTA and VCF output

Add `--output-vcf calls.vcf.gz --sample HG002` to the inference command to generate FASTA and phased variant calls in one invocation:

```bash
./DipGenie --gindex panel.gindex --sr -r1 SR.R1.fastq.gz -r2 SR.R2.fastq.gz -t8 -R18 --out run --sample HG002 --output-vcf calls.vcf.gz
```

The dipcall 0.3 assembly stages are linked into the binary: minimap2 2.31
assembly alignment, dipcall alignment filtering, HTSbox pileup, diploid GT
conversion, and callable BED generation. `make` builds these pinned sources.
There is no runtime dependency on run-dipcall, Perl, k8, samtools, bedtk or an
external minimap2/HTSbox executable. Normalization, PASS/called-allele filtering,
multi-component joining and CSI indexing also run in process, without bcftools.
The normalizer handles the internal caller's literal DNA alleles and GT/AD
fields; it is not an arbitrary third-party VCF transformation interface.
Haplotype order and sample identity are preserved. Raw calls,
callable BEDs, backend versions and logs remain in a private sibling
`.dipgenie-dipcall-*` directory. Calling never uses a truth BED. This is the
diploid all-contigs policy; no sex-specific PAR policy is inferred silently.

The primary outputs are `all-components.fa`, `run.tsv` (per component for multi-component inputs), and the optional VCF. Output directories must be new. Logs and intermediate inputs are retained on failure.

## Performance

Work within each component is parallel, and the result is the same for any
number of threads. Components are processed one after another. The search is
heuristic; `approximation_ratio` in `run.tsv` bounds how far the returned pair
can be from the optimum of the objective (`NULL` if no finite ratio is
available). It is not a guarantee about F1 or phasing accuracy.

## Tests and experiments

`make check` runs exact-score and bound tests, serial/parallel parity, raw SR/Hi-C/mixed DAG and cyclic toys, paired component routing, VCF/GFA/index round trips, embedded assembly-caller fixtures and invalid-input guards. It also runs a complete raw-input-to-VCF test with an empty `PATH`:

```bash
python3 test/joint/raw_toy_test.py --executable ./DipGenie --libraries mixed --recombinant --dipcall
```

Optional caller checks compare against the dipcall kit and bcftools, used only
as test oracles:

```bash
python3 test/joint/assembly_parity.py build/test_assembly_calling --kit /path/to/dipcall.kit
python3 test/joint/variant_output_parity.py build/test_assembly_calling --bcftools /path/to/bcftools
```

The [paper benchmarks](../expts/Reproduce) (HG002 chromosome 1 and the MHC) can be reproduced from download to evaluation.
