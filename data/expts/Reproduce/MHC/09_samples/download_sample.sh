#!/usr/bin/env bash
# Whole-genome Illumina reads of the gene-recovery samples, as paired FASTQs under $WORK/samples/<sample>/download.
# HG002 uses the chromosome 1 and MHC library (SRR11321732); the others follow Mishra et al. 2026 (Table S4).
# Usage: CONFIG=/abs/config.sh bash download_sample.sh HG002|HG005|HG01106|HG02055
set -Eeuo pipefail
S=${1:?sample}
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"
D=$WORK/samples/$S/download; mkdir -p "$D"; cd "$D"
S3=https://s3-us-west-2.amazonaws.com/human-pangenomics/working
case $S in
  HG002)
    [ -s R1.fastq.gz ] || { prefetch --max-size 200G -O . SRR11321732 && fasterq-dump --split-files -e 32 -O . SRR11321732 \
      && pigz -p 32 SRR11321732_1.fastq SRR11321732_2.fastq && mv SRR11321732_1.fastq.gz R1.fastq.gz && mv SRR11321732_2.fastq.gz R2.fastq.gz; } ;;
  HG005)
    for m in 1 2; do [ -s R$m.fastq.gz ] || curl -fsSL --retry 10 -C - -o R$m.fastq.gz \
      $S3/HPRC_PLUS/HG005/raw_data/Illumina/child/HG005.novaseq.pcr-free.30x.R$m.fastq.gz; done ;;
  HG01106|HG02055)
    P=$([ "$S" == HG01106 ] && echo HPRC || echo HPRC_PLUS)
    [ -s "$S.cram" ] || curl -fsSL --retry 10 -C - -o "$S.cram" "$S3/$P/$S/raw_data/Illumina/child/$S.final.cram"
    # CRAM reference sequences are fetched by MD5 from the EBI reference server.
    export REF_PATH="https://www.ebi.ac.uk/ena/cram/md5/%s" REF_CACHE=$WORK/samples/ref_cache/%2s/%2s/%s
    [ -s R1.fastq.gz ] || samtools collate -@16 -u -O "$S.cram" tmp_collate \
      | samtools fastq -@16 -n -s /dev/null -0 /dev/null -1 R1.fastq.gz -2 R2.fastq.gz - ;;
  *) echo "Unknown sample $S" >&2; exit 2 ;;
esac
