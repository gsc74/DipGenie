#!/usr/bin/env bash
# Locityper 1.8.2 with the commands of DiGi (Mishra et al. 2026, Supplementary Tables S5-S6), on CHM13 v2.0.
# Usage: locityper.sh database | run <sample> <depth>
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/common.sh"
export PATH=$LOCITYPER_ENV/bin:$PATH
L=$GB/locityper; REF=$WORK/reference/CHM13v2.fa; JF=$L/chm13.k25.jf
mkdir -p "$L"
case ${1:?database|run} in
database)
  test -s "$GB/loci.chr6.bed"
  [ -s "$REF.fai" ] || samtools faidx "$REF"
  [ -s "$JF" ] || jellyfish count --canonical --lower-count 2 --out-counter-len 2 --mer-len 25 \
      --threads "$THREADS" --size 3G --output "$JF" "$REF"
  # One FASTA per panel haplotype (108, HG002 and CHM13 excluded); the file name is the haplotype name.
  P=$L/panel; mkdir -p "$P"
  cut -f1 "$WORK/panel/panel.109.fa.fai" | grep -v '^CHM13#' | while read -r id; do
    f=$P/${id%#MHC}.fa; f=${f//#/.}; [ -s "$f" ] || samtools faidx "$WORK/panel/panel.109.fa" "$id" > "$f"; done
  [ "$(ls "$P"/*.fa | wc -l)" -eq 108 ]
  [ -s "$L/haps/targets.bed" ] || "$LOCITYPER_ENV/share/locityper-extra/extract-targets.sh" -i "$P" \
      -c "$GB/loci.chr6.bed" -r "$REF" -o "$L/haps" -@ "$THREADS"
  [ -d "$L/db/loci" ] || locityper target -d "$L/db" -r "$REF" -j "$JF" -L "$L/haps/targets.bed" -@ "$THREADS"
  for d in "$L"/db/loci/*/; do
    [ -s "$d/haplotypes.paf.gz" ] || locityper align -i "$d/haplotypes.fa.gz" -o "$d/haplotypes.paf.gz" -A -@ "$THREADS"
  done
  touch "$L/DATABASE_COMPLETE" ;;
run)
  S=${2:?sample} D=${3:?depth}; test -e "$L/DATABASE_COMPLETE"
  R=$READS/$S/SR/$D; O=$L/runs/$S/$D; mkdir -p "$O"
  # Reads cover only the MHC, so background read depth and insert size are estimated on the MHC itself.
  [ -s "$O/preproc/success" ] || /usr/bin/time -v -o "$O/preproc.resources.txt" locityper preproc -i "$R/R1.fastq" "$R/R2.fastq" \
      -r "$REF" -j "$JF" -b "$MHC_REGION" -o "$O/preproc" -@ "$THREADS" > "$O/preproc.log" 2>&1
  [ -s "$O/gt/success" ] || /usr/bin/time -v -o "$O/genotype.resources.txt" locityper genotype -i "$R/R1.fastq" "$R/R2.fastq" \
      -d "$L/db" -p "$O/preproc" -o "$O/gt" -@ "$THREADS" > "$O/genotype.log" 2>&1
  "$PYTHON" "$here/selected.py" locityper "$S" "$D" ;;
*) exit 2 ;;
esac
