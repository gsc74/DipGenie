# Experiments

Build and test DipGenie using the [repository instructions](../../README.md).

Scripts that reproduce the results of the DipGenie v2.1 paper: the [chromosome 1 and MHC benchmarks](../../perf.md) and [MHC gene recovery](../docs/mhc_perf.md).
- [Reproduce/Chromosome_1](Reproduce/Chromosome_1/README.md): HG002 chromosome 1: download of the HPRC release 2 panel, reads, references and GIAB truth; leave-one-out panel filtering; nested short-read and Hi-C subsets (2x to Total); DipGenie v2.1; VG + HapCUT2 and PanGenie + HapCUT2; evaluation; and the SNP error analysis.
- [Reproduce/MHC](Reproduce/MHC/README.md): HG002 MHC on a cyclic graph: DipGenie v2.1 and VG + HapCUT2, recombination bound and linkage weight sweeps, and gene recovery on four samples with VG, COSIGT and Locityper.
