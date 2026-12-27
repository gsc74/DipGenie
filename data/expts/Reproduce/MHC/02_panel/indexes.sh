#!/usr/bin/env bash
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"
ROOT="$WORK"
gfa=$(cat "$ROOT/graphs/graph.path")
printf '%s\n' "$gfa" > "$ROOT/graphs/graph.path"
mkdir -p "$ROOT/graphs/vg-index" "$ROOT/graphs/dipgenie-index"
vgdir="$ROOT/graphs/vg-index"
/usr/bin/time -v -o "$vgdir/gbwt.resources.txt" "$VG" gbwt -G "$gfa" \
  --num-jobs "$THREADS" --num-threads "$THREADS" --set-reference CHM13 -g "$vgdir/panel.gbz" \
  > "$vgdir/gbwt.log" 2>&1
"$VG" paths -x "$vgdir/panel.gbz" -F > "$vgdir/panel.reconstructed.fa"
"$PYTHON" "$here/validate_graph.py" "$vgdir/panel.reconstructed.fa"
"$VG" index -t "$THREADS" --no-nested-distance -j "$vgdir/panel.dist" "$vgdir/panel.gbz" > "$vgdir/distance.log" 2>&1
"$VG" gbwt --num-threads "$THREADS" -r "$vgdir/panel.ri" -Z "$vgdir/panel.gbz" > "$vgdir/rindex.log" 2>&1
"$VG" haplotypes -v2 -t"$THREADS" -d "$vgdir/panel.dist" -H "$vgdir/panel.hapl" "$vgdir/panel.gbz" \
  > "$vgdir/haplotypes.log" 2>&1
/usr/bin/time -v -o "$ROOT/graphs/dipgenie-index/index.resources.txt" "$DIPGENIE" \
  --gfa "$gfa" --REF 'CHM13#0' --write-index "$ROOT/graphs/dipgenie-index/graph.gindex" -t"$THREADS" \
  > "$ROOT/graphs/dipgenie-index/index.log" 2>&1
resolved_vg=$(command -v "$VG")
sha256sum "$gfa" "$resolved_vg" "$DIPGENIE" \
  > "$ROOT/graphs/input-and-tools.sha256"
touch "$ROOT/graphs/INDEXES_COMPLETE"
