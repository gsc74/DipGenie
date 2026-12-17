#!/usr/bin/env bash
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"
"$PYTHON" "$here/collect.py"
"$PYTHON" "$here/verify.py" --input "$WORK/results/benchmark.json"
"$PYTHON" "$here/qv.py" collect
"$PYTHON" "$here/qv_metrics.py" --input "$WORK/results/benchmark.json" --qv "$WORK/results/qv.json"
"$PYTHON" "$here/collect_runtime.py" --work "$WORK" --input "$WORK/results/benchmark.json" --output "$WORK/results/runtime.json"
"$PYTHON" "$here/plot.py" --input "$WORK/results/benchmark.json" --runtime "$WORK/results/runtime.json" --qv "$WORK/results/qv.json" --genes "$WORK/results/genes.json" --output-dir "$REPO/data/docs/figures" --values-output "$WORK/results/mhc_plot_values.csv"
"$PYTHON" "$here/report.py" --input "$WORK/results/benchmark.json" --qv "$WORK/results/qv.json" --genes "$WORK/results/genes.json" --blog "$REPO/data/docs/mhc_perf.md"
"$PYTHON" "$here/../package_data.py" --source-dir "$WORK/results" --prefix results
