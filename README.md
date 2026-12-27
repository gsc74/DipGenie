[![BioConda Install](https://img.shields.io/conda/dn/bioconda/dipgenie?label=BioConda%20Installs)](https://anaconda.org/bioconda/dipgenie)

## <div align="center"><span style="color:red;"><b>DipGenie</b></span> (<span style="color:red;"><b>D</b></span>iploid <span style="color:red;"><b>G</b></span>enome <span style="color:red;"><b>i</b></span>nference)</div>

DipGenie infers the two haplotypes of a diploid genome from a pangenome graph or VCF panel, using short reads, Hi-C reads or both. It outputs the haplotypes as FASTA and phased variants as VCF.

## Installation

Requires Linux, a C++17 compiler, zlib and Boost.

```bash
git clone --recursive https://github.com/gsc74/DipGenie
cd DipGenie
make -j8
make check    # optional
```

DipGenie is also on [Bioconda](https://anaconda.org/bioconda/dipgenie): `conda install -c bioconda dipgenie`.

## Usage

Index the panel once, then run:

```bash
./DipGenie --vcf panel.vcf.gz --reference ref.fa --write-index panel.gindex        # or: --gfa panel.gfa --REF CHM13
./DipGenie --gindex panel.gindex --sr -r1 SR.R1.fq.gz -r2 SR.R2.fq.gz \
  --hic -h1 HiC.R1.fq.gz -h2 HiC.R2.fq.gz -t64 -R auto --out run --sample HG002 --output-vcf calls.vcf.gz
```

Haplotypes are in `run/all-components.fa`. See [all options](data/docs/usage.md) or run `./DipGenie --help`.

The latest pangenome VCFs are listed on the [PanGenie data page](https://pangenie.readthedocs.io/en/latest/data.html). Use the VCFs in the "PanGenie input VCF" column with the corresponding reference: [CHM13](https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz) or [GRCh38](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fasta.gz).

## Try DipGenie on small data

This example infers the MHC haplotypes of the HG002 genome from 2× short reads, using a small panel of 4 haplotypes.

```bash
# From the DipGenie project folder
# Build the index
./DipGenie --vcf test/MHC_4.vcf.gz --reference test/MHC-CHM13.0.fa.gz --write-index test/MHC_4.gindex -t16

# Run inference
./DipGenie --gindex test/MHC_4.gindex --sr -r1 test/HG002.mhc.R1.fq.gz -r2 test/HG002.mhc.R2.fq.gz \
  -t16 -R18 --out HG002 --sample HG002 --output-vcf HG002.vcf.gz
```

When the run finishes, the two inferred haplotypes are written to `HG002/all-components.fa` and the phased variants to `HG002.vcf.gz`. The output directory also contains logs and intermediate files, which can be safely ignored.

## Results

We tested DipGenie v2.1 on HG002 with Illumina short reads and Hi-C reads, subsampled from 2× to all reads.

- **Chromosome 1** (HPRC release 2 panel, HG002 left out), against VG and PanGenie genotypes phased with HapCUT2. DipGenie has the highest SV F1 at every depth and the highest SNP F1 up to 16×; above that, SNP F1 is within 0.004 of the best pipeline. With Hi-C, it orients phase blocks along the whole chromosome from 8×; the pipelines reach this only at 32×. A run takes 2.5–5.6 h on 64 cores.
- **MHC** (cyclic graph of 108 haplotypes), against VG + HapCUT2. With Hi-C, DipGenie has the highest SV F1 and the lowest switch and Hamming error at every depth. At 2×, its SNP F1 is 0.96, against 0.34 for VG. A run takes under 4 minutes.
- **MHC gene recovery** on four genomes absent from the panel. From 1× short reads, DipGenie recovers 89–96% of the gene copies at ≥99.9% identity, more than VG, COSIGT and Locityper.

Read more: [chromosome 1 and MHC benchmarks](perf.md) · [MHC gene recovery](data/docs/mhc_perf.md).

## Algorithm overview

<p align="center"><img src="data/docs/figures/overview.png" width="720"></p>

DipGenie infers two mosaic paths, P<sub>1</sub> and P<sub>2</sub>, through the pangenome graph, with at most `R` recombinations in total. It maximizes a coverage score plus λ times a linkage score. The coverage score rewards paths that agree with the k-mer counts in the reads, which indicate whether each k-mer is homozygous (on both paths), heterozygous (on one) or absent. The linkage score rewards k-mers linked by read pairs or Hi-C pairs that lie on the same path, which phases the two haplotypes. A dynamic program solves this on cyclic graphs, and each run reports an approximation ratio.

## Future work

- Support novel variant augmentation during genome inference.

## Publications

- **Ghanshyam Chandra, William T. Doan and Daniel Gibney**. Haplotype-resolved diploid genome inference on pangenome graphs. *Bioinformatics Advances* (in press); *bioRxiv* (doi: [10.1101/2025.11.26.690754](https://doi.org/10.1101/2025.11.26.690754))
- **William T. Doan and Ghanshyam Chandra**. Linkage-aware diploid genome inference using pangenome graphs. *bioRxiv* (doi: [10.64898/2026.11.30.770268](https://doi.org/10.64898/2026.11.30.770268))

## License

See [LICENSE](LICENSE).
