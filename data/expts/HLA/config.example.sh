# Keep the edited copy outside the repository and export HLA_CONFIG=/path/config.sh.
HLA_WORK=/path/to/hla-study
MHC_WORK=/path/to/existing-mhc-study
THREADS=64
PYTHON=python3
MAMBA=mamba
HLA_ENVS=$HLA_WORK/envs
HLA_SOFTWARE=$HLA_WORK/software
IMMUANNOT=$MHC_WORK/software/Immuannot
IMMUANNOT_REFERENCE=$IMMUANNOT/Data-2024Feb02
# Put the same minimap2 used for the MHC annotations on PATH.
MINIMAP2_DIR=/path/to/minimap2/bin
# No whole-genome FASTQ files are required. MHC_WORK contains the existing
# reads/SR, reads/HiFi-SRR34290934, runs/SR and denovo/runs/HiFi directories.
