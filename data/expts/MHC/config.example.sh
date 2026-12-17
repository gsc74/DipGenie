# Copy to an external config.sh and export CONFIG=/absolute/path/config.sh.
REPO=/path/to/DipGenie
WORK=/path/to/mhc-study
THREADS=64
PYTHON=python3                           # Python 3.11+ with pysam
SAMPLE=HG002
R_V1=10                                 # 2*ceil(E[R]) for all 109 reference paths.
R_V2=18                                 # 2*ceil(E[R]) for the 51 selected reference paths.
TOP_H=51                                # v2 panel selection; exposed by the supplied CLI patch.
DIPGENIE_V1=/path/to/DipGenie-v1.0/DipGenie
DIPGENIE=$WORK/software/DipGenie-v2-allpanel/DipGenie # Release v2 plus the supplied panel-cap patch.
BCFTOOLS=bcftools                        # 1.25
SAMTOOLS=samtools                        # 1.23
BWA_REFERENCE=$WORK/download/chm13v2.0.fa.gz # Unmasked CHM13 without chrEBV; chromosome 6 matches the evaluation reference.
BWA_MEM2=bwa-mem2                        # 2.3
VG=vg                                   # 1.78.0
KMC=kmc                                 # 3.2.4
KMC_TOOLS=kmc_tools                     # From the same KMC 3.2.4 distribution; used for QV.
Q100_MATERNAL=$WORK/evaluation-cache/mat.fa # Q100 v1.1 chr6, extracted by the phasing evaluator.
Q100_PATERNAL=$WORK/evaluation-cache/pat.fa # Same truth assemblies for QV, SER and MM.
PGGB=pggb                               # 0.7.4
VCFBUB=vcfbub                           # From the PGGB environment
PANGENIE_DIR=/path/to/PanGenie-4.2.2
HAPCUT2_DIR=/path/to/HapCUT2-1.3.4/build
PAV_HOME=/path/to/pav-2.4.6              # Upstream commit 88df4dbfa59846b62e2d240b052b069a359ac22e
PAV_PYTHON=/path/to/pav-environment/bin/python  # Snakemake 8.20.3; PAV dependencies installed
PAV_CORES=48
RTG=rtg                                 # 3.13
TRUVARI=truvari                         # 5.5.0
YAK=yak                                 # r93
HIFIASM=/path/to/hifiasm/hifiasm          # 0.25.0-r726
MINIMAP2=minimap2                        # 2.31-r1302
IMMUANNOT=$WORK/software/Immuannot        # 31362c370123f6706a04ffdda6a3bf0c108328e0
IMMUANNOT_REFERENCE=$IMMUANNOT/Data-2024Feb02
GENE_THREADS=3                          # Annotation threads; genes.sh downloads the pinned references.
MERYL_DIR=/path/to/meryl-1.4.1/bin
MERQURY=/path/to/merqury
PREFETCH=prefetch
FASTERQ_DUMP=fasterq-dump
# hap.py 0.3.15, MAFFT 7.526, minimap2 2.31-r1302 and PAV's other
# dependencies must be on PATH in their respective environments.

# Public input files after download; paths can instead point to existing copies.
SR_R1=$WORK/download/SRR11321732_1.fastq
SR_R2=$WORK/download/SRR11321732_2.fastq
HIC_R1=$WORK/download/HG002.HiC_2_NovaSeq_rep1_run2_S1_L001_R1_001.fastq.gz
HIC_R2=$WORK/download/HG002.HiC_2_NovaSeq_rep1_run2_S1_L001_R2_001.fastq.gz
HIFI_READS=$WORK/download/SRR34290934.fastq.gz
