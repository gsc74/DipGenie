#!/usr/bin/env bash
# Shared settings for the COSIGT and Locityper gene-recovery baselines.
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"
set -a
: "${GB:=$WORK/gene-baselines}" "${READS:?Set READS to the select_mhc.py output root (READS/<sample>/SR/<depth>)}"
: "${IMMUANNOT:=$WORK/software/Immuannot}" "${IMMUANNOT_REFERENCE:=$IMMUANNOT/Data-2024Feb02}"
: "${LOCITYPER_ENV:?Set LOCITYPER_ENV (conda env with locityper 1.8.2, jellyfish, samtools, minimap2)}"
: "${COSIGT_WORK:=$GB/cosigt}"
MHC_REGION=chr6:28381555-33301857
set +a
mkdir -p "$GB"
