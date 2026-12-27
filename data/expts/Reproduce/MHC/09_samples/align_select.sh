#!/usr/bin/env bash
# Align one sample's whole-genome reads with the chromosome 1 command (bwa-mem2 -K 100000000, CHM13 v2.0) and
# stream them into select_mhc.py: pairs with both mates inside the MHC, nested 2x..Total sets (seed 42).
# Usage: CONFIG=/abs/config.sh bash align_select.sh <sample>   -> $READS/<sample>/SR/<depth>/R{1,2}.fastq
set -Eeuo pipefail
S=${1:?sample}
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"
: "${READS:?Set READS}" "${CHM13_FASTA:?Set CHM13_FASTA (chm13v2.0.fa.gz with its bwa-mem2 index)}"
D=$WORK/samples/$S/download; mkdir -p "$READS"
bwa-mem2 mem -K 100000000 -t "$THREADS" -R "@RG\tID:$S\tSM:$S\tPL:ILLUMINA" "$CHM13_FASTA" "$D/R1.fastq.gz" "$D/R2.fastq.gz" \
    2> "$READS/$S.bwa.log" | "$PYTHON" "$here/select_mhc.py" --sam - --output "$READS/$S" --sample "$S"
