#!/usr/bin/env bash
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"
mkdir -p "$WORK/graphs/pggb"
"$SAMTOOLS" faidx "$WORK/panel/panel.109.fa"
"$PGGB" -i "$WORK/panel/panel.109.fa" -o "$WORK/graphs/pggb" \
  -n109 -t"$THREADS" -p98 -s5000 -v > "$WORK/graphs/pggb.log" 2>&1
mapfile -t graphs < <(rg --files "$WORK/graphs/pggb" -g '*.smooth.final.gfa')
[[ ${#graphs[@]} == 1 ]]
printf '%s\n' "${graphs[0]}" > "$WORK/graphs/graph.path"
