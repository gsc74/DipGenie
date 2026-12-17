#!/usr/bin/env bash
# Pinned COSIGT workflow; only existing regional reads and panel sequences are used.
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/common.sh"
export COSIGT_WORK=${COSIGT_WORK:-$HLA_WORK/cosigt}
C=$COSIGT_WORK
mkdir -p "$C" "$C/provenance"
action=${1:?Usage: cosigt.sh install|prepare|run [depth]}
if [[ "$action" == install ]]; then
 mkdir -p "$C/software" "$C/pins" "$C/bin"
 "$PYTHON" - "$here/hla_data.zip" "$C/pins" <<'PY'
import sys,zipfile
from pathlib import Path
with zipfile.ZipFile(sys.argv[1]) as z:
 for name in ['conda-explicit.txt','pggb-conda-explicit.txt','gfainject-conda-explicit.txt']:
  Path(sys.argv[2],name).write_bytes(z.read('cosigt/'+name))
PY
 for item in env:conda-explicit.txt pggb-env:pggb-conda-explicit.txt gfainject-env:gfainject-conda-explicit.txt; do
  name=${item%%:*};pin=${item#*:}
  if [[ ! -d "$C/$name/conda-meta" ]]; then
   "${MAMBA:-mamba}" create -y -p "$C/$name" --file "$C/pins/$pin"
  fi
 done
 if [[ ! -d "$C/software/cosigt/.git" ]]; then
  git clone https://github.com/davidebolo1993/cosigt.git "$C/software/cosigt"
 fi
 git -C "$C/software/cosigt" checkout --detach 4b345e6c17c46665913e26c74069e03b76890ba1
 cat > "$C/bin/pggb" <<'WRAPPER'
#!/usr/bin/env bash
set -euo pipefail
export PATH="$COSIGT_WORK/pggb-env/bin:$PATH"
exec "$COSIGT_WORK/pggb-env/bin/pggb" "$@"
WRAPPER
 cat > "$C/bin/gfainject" <<'WRAPPER'
#!/usr/bin/env bash
set -euo pipefail
exec "$COSIGT_WORK/gfainject-env/bin/gfainject" "$@"
WRAPPER
 chmod +x "$C/bin/pggb" "$C/bin/gfainject"
 exit 0
fi
export PATH="$C/bin:$C/env/bin:$PATH" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
if [[ "$action" == prepare ]]; then
 if [[ -e "$C/workflow-graph" ]]; then echo 'Reference preparation already started; use a fresh COSIGT_WORK.' >&2;exit 2;fi
 test -s "$MHC_WORK/panel/panel.109.fa"
 test -s "$MHC_WORK/panel/reference.fa"
 mkdir -p "$C/reference-annotation"
 /usr/bin/time -v -o "$C/reference-annotation/resources.txt" bash "$IMMUANNOT/scripts.pub.v3/immuannot.sh" -c "$MHC_WORK/panel/reference.fa" -r "$IMMUANNOT_REFERENCE" -o "$C/reference-annotation/annotation" -t 64
 python "$here/cosigt_prepare.py"
 bwa-mem2 index -p "$C/references/ref" "$MHC_WORK/panel/reference.fa"
 cd "$C/workflow-graph"
 /usr/bin/time -v -o "$C/provenance/refinement.resources.txt" python "$here/cosigt_refine.py"
 /usr/bin/time -v -o "$C/provenance/reference-indexes.resources.txt" python "$here/cosigt_reference_indexes.py"
 touch "$C/REFERENCES_COMPLETE"
 exit 0
fi
[[ "$action" == run ]] || { echo "Unknown action: $action" >&2;exit 2; }
depth=${2:?Specify read depth}
case "$depth" in 2x|4x|8x|16x|32x|Total) ;; *) exit 2;; esac
test -e "$C/REFERENCES_COMPLETE"
[[ ! -e "$C/runs/$depth" ]] || { echo "Refusing to overwrite $C/runs/$depth" >&2;exit 2; }
python "$here/cosigt_prepare_run.py" "$depth"
out="$C/runs/$depth";alignment="$C/alignments/$depth"
mkdir -p "$alignment"
export depth alignment
set +e
(
 set -euo pipefail
 /usr/bin/time -v -o "$alignment/resources.txt" bash -c 'set -euo pipefail; bwa-mem2 mem -t 56 "$COSIGT_WORK/references/ref" "$MHC_WORK/reads/SR/$depth/R1.fastq" "$MHC_WORK/reads/SR/$depth/R2.fastq" | samtools sort -@ 7 -o "$alignment/reads.bam"; samtools index -@ 8 "$alignment/reads.bam"'
 samtools quickcheck "$alignment/reads.bam"
 cd "$out"
 /usr/bin/time -v -o genotyping.resources.txt snakemake --snakefile workflow/Snakefile --cores 64 --resources mem_mb=450000 --rerun-triggers mtime --notemp --printshellcmds cosigt
 /usr/bin/time -v -o extraction.resources.txt python "$here/cosigt_extract.py" "$depth"
 /usr/bin/time -v -o annotation.resources.txt bash "$IMMUANNOT/scripts.pub.v3/immuannot.sh" -c selected.fa -r "$IMMUANNOT_REFERENCE" -o annotation -t 64
) > "$out/stdout.log" 2> "$out/stderr.log"
code=$?
set -e
printf '%s\n' "$code" > "$out/exit-code.txt"
exit "$code"
