#!/usr/bin/env bash
# Usage: run.sh t1k|spechla|fufihla|DipGenie-v2|hifiasm|cosigt 2x|4x|8x|16x|32x|Total
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/common.sh"
tool=${1:?};depth=${2:?}
if [[ "$tool" == cosigt ]]; then exec bash "$here/cosigt.sh" run "$depth"; fi
case "$depth" in 2x|4x|8x|16x|32x|Total) ;; *) exit 2;; esac
out="$HLA_WORK/runs/$tool/$depth"
if [[ -f "$out/exit-code.txt" ]]; then echo "Refusing to overwrite $out"; exit 2; fi
mkdir -p "$out"
R1="$MHC_WORK/reads/SR/$depth/R1.fastq"
R2="$MHC_WORK/reads/SR/$depth/R2.fastq"
test -s "$HLA_WORK/references/COMPLETE"
case "$tool" in
 t1k)
  cmd=(perl "$HLA_SOFTWARE/T1K/run-t1k" -1 "$R1" -2 "$R2" -f "$HLA_WORK/references/t1k-3.55.0/hla_dna_seq.fa" --preset hla-wgs -t "$THREADS" -o HG002 --od "$out/output");;
 spechla)
  export CONDA_PREFIX="$HLA_ENVS/spechla"
  export PATH="$HLA_SOFTWARE/spechla-dependency-bin:$CONDA_PREFIX/bin:$PATH"
  export SPECHLA_DB="$HLA_WORK/references/spechla-3.55.0"
  cmd=(spechla -n HG002 -1 "$R1" -2 "$R2" -o "$out/output" -j "$THREADS" -l 0 -i "$SPECHLA_DB");;
 fufihla)
  export CONDA_PREFIX="$HLA_ENVS/fufihla"
  export PATH="$CONDA_PREFIX/bin:$PATH"
  cmd=(fufihla --fa "$MHC_WORK/reads/HiFi-SRR34290934/$depth/HG002.fastq.gz" --out "$out/output" --hifi --debug);;
 DipGenie-v2|hifiasm)
  if [[ "$tool" == DipGenie-v2 ]]; then native="$MHC_WORK/runs/SR/$depth/DipGenie-v2"; else native="$MHC_WORK/denovo/runs/HiFi/$depth/hifiasm"; fi
  export PATH="${MINIMAP2_DIR:?}:$PATH"
  for hap in 1 2; do
   test -f "$native/hap$hap.fa"
   if [[ ! -s "$native/hap$hap.fa" ]]; then continue; fi
   mkdir -p "$out/hap$hap"
   cmd=(bash "$IMMUANNOT/scripts.pub.v3/immuannot.sh" -c "$native/hap$hap.fa" -r "$IMMUANNOT_REFERENCE" -o "$out/hap$hap/annotation" -t "$THREADS")
   printf '%q ' "${cmd[@]}" > "$out/hap$hap/command.sh"
   set +e
   /usr/bin/time -v -o "$out/hap$hap/resources.txt" "${cmd[@]}" > "$out/hap$hap/stdout.log" 2> "$out/hap$hap/stderr.log"
   code=$?
   set -e
   if [[ "$code" -ne 0 || ! -s "$out/hap$hap/annotation.gtf.gz" ]]; then
    if [[ "$code" -eq 0 ]]; then code=1; fi
    printf '%s\n' "$code" > "$out/exit-code.txt"
    exit "$code"
   fi
  done
  printf '0\n' > "$out/exit-code.txt"
  exit 0;;
 *) echo "Unsupported tool: $tool"; exit 2;;
esac
printf '%q ' "${cmd[@]}" > "$out/command.sh"
printf '\n' >> "$out/command.sh"
set +e
/usr/bin/time -v -o "$out/resources.txt" "${cmd[@]}" > "$out/stdout.log" 2> "$out/stderr.log"
code=$?
set -e
printf '%s\n' "$code" > "$out/exit-code.txt"
exit "$code"
