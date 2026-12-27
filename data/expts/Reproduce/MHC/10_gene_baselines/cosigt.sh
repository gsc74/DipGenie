#!/usr/bin/env bash
# COSIGT 0.2 (workflow 4b345e6), standard assemblies mode (gene bodies plus 5 kb flanks, refined by impg): one PGGB graph per locus from the
# 108 panel haplotypes plus CHM13; conda environments pinned in pins/.
# Usage: cosigt.sh install | prepare | run <sample> <depth>
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/common.sh"
C=$COSIGT_WORK; mkdir -p "$C/provenance"
case ${1:?install|prepare|run} in
install)
  mkdir -p "$C/software" "$C/pins" "$C/bin"
  cp "$here"/pins/*.txt "$C/pins/"
  for item in env:conda-explicit.txt pggb-env:pggb-conda-explicit.txt gfainject-env:gfainject-conda-explicit.txt; do
    [ -d "$C/${item%%:*}/conda-meta" ] || "${MAMBA:-mamba}" create -y -p "$C/${item%%:*}" --file "$C/pins/${item#*:}"; done
  [ -d "$C/software/cosigt/.git" ] || git clone https://github.com/davidebolo1993/cosigt.git "$C/software/cosigt"
  git -C "$C/software/cosigt" checkout --detach 4b345e6c17c46665913e26c74069e03b76890ba1
  printf '#!/usr/bin/env bash\nexport PATH="%s/pggb-env/bin:$PATH"\nexec "%s/pggb-env/bin/pggb" "$@"\n' "$C" "$C" > "$C/bin/pggb"
  printf '#!/usr/bin/env bash\nexec "%s/gfainject-env/bin/gfainject" "$@"\n' "$C" > "$C/bin/gfainject"
  chmod +x "$C/bin/pggb" "$C/bin/gfainject"; exit 0 ;;
esac
export PATH="$C/bin:$C/env/bin:$PATH" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
case $1 in
prepare)
  [ ! -e "$C/REFERENCES_COMPLETE" ] || exit 0
  test -s "$GB/loci.mhc.bed"
  python "$here/cosigt_prepare.py"
  [ -s "$C/references/ref.bwt.2bit.64" ] || bwa-mem2 index -p "$C/references/ref" "$WORK/panel/reference.fa"
  (cd "$C/workflow-graph" && python "$here/cosigt_refine.py" && python "$here/cosigt_reference_indexes.py")
  touch "$C/REFERENCES_COMPLETE" ;;
run)
  S=${2:?sample} D=${3:?depth}; test -e "$C/REFERENCES_COMPLETE"
  [ -d "$C/workflow-runs" ] || python "$here/cosigt_workflow.py" "$C/software/cosigt/cosigt_smk/workflow" "$C/workflow-runs"
  R=$READS/$S/SR/$D; O=$C/runs/$S/$D; A=$C/alignments/$S/$D
  if [ ! -e "$O/COMPLETE" ]; then
    rm -rf "$O" "$A"; mkdir -p "$A"; python "$here/cosigt_prepare_run.py" "$S" "$D"
    /usr/bin/time -v -o "$A/resources.txt" bash -c "set -euo pipefail; bwa-mem2 mem -t $THREADS '$C/references/ref' '$R/R1.fastq' '$R/R2.fastq' | samtools sort -@ 8 -o '$A/reads.bam'; samtools index '$A/reads.bam'"
    (cd "$O" && /usr/bin/time -v -o genotyping.resources.txt snakemake --snakefile workflow/Snakefile --cores "$THREADS" \
       --resources mem_mb=450000 --rerun-triggers mtime --notemp --printshellcmds cosigt) > "$O/stdout.log" 2> "$O/stderr.log"
    touch "$O/COMPLETE"
  fi
  "$PYTHON" "$here/selected.py" cosigt "$S" "$D" ;;
*) exit 2 ;;
esac
