#!/usr/bin/env bash
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/common.sh"
ref="$HLA_WORK/references"
if [[ -e "$ref/COMPLETE" ]]; then echo 'References already prepared.'; exit 0; fi
mkdir -p "$ref/IMGTHLA/wmda"
for name in hla.dat.zip hla_gen.fasta hla_nuc.fasta Allelelist.txt wmda/hla_nom_g.txt; do
 curl -fL --retry 3 -o "$ref/IMGTHLA/$name" "https://raw.githubusercontent.com/ANHIG/IMGTHLA/3550/$name"
done
unzip -p "$ref/IMGTHLA/hla.dat.zip" > "$ref/IMGTHLA/hla.dat"
perl "$HLA_SOFTWARE/T1K/t1k-build.pl" -d "$ref/IMGTHLA/hla.dat" -o "$ref/t1k-3.55.0" --prefix hla
if [[ ! -d "$ref/spechla-3.55.0" ]]; then cp -a "$HLA_ENVS/spechla/share/spechla/db" "$ref/spechla-3.55.0"; fi
# Preserve the upstream renewal procedure; only pin its input and output paths.
curl -fL --retry 3 -o "$ref/renew_upstream.pl" https://raw.githubusercontent.com/deepomicslab/SpecHLA/360a3471f97e6e8abc5e02d55e8cda67edbd16d6/bin/renew_HLA_annotation_db.pl
"$PYTHON" - "$ref" <<'PY'
from pathlib import Path
import sys
r=Path(sys.argv[1]);s=(r/'renew_upstream.pl').read_text()
clone='`git clone https://github.com/ANHIG/IMGTHLA.git --depth 1`;'
assert s.count(clone)==1
s=s.replace(clone,'# Use the pinned local 3.55.0 download.')
assert s.count('my $db_dir = "../db";')==1
s=s.replace('my $db_dir = "../db";','my $db_dir = $ENV{HLA_SPEC_DB};')
(r/'renew_pinned.pl').write_text(s)
PY
export HLA_SPEC_DB="$ref/spechla-3.55.0"
export PATH="$HLA_ENVS/spechla/bin:$PATH"
cd "$ref"
perl renew_pinned.pl
"$PYTHON" - "$ref" <<'PY'
from pathlib import Path
import sys
r=Path(sys.argv[1])
assert '3.55.0' in (r/'spechla-3.55.0/HLA/Allelelist.txt').read_text()
for g in ['A','B','C','DRB1','DQA1','DQB1']:
 assert (r/f'spechla-3.55.0/HLA/whole/HLA_{g}.nin').stat().st_size>0
PY
date -u +%FT%TZ > COMPLETE
