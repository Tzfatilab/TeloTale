#!/bin/bash
# Run the post-analysis step (r_analysis) on a frozen copy of a run, with R or
# with the Python port, so their outputs can be compared file by file.
#
# Usage: bash tests/run_r_analysis_check.sh <r|python> <snapshot dir> <output dir>
#   <snapshot dir> holds three/ (results/nanotel + processing/aligned, as they
#   are just before r_analysis runs) and config_template.json (paths as @ROOT@).
set -euo pipefail
ENGINE="$1"; SNAP="$2"; OUT="$3"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${PYTHON:-$ROOT/.venv/bin/python}"
rm -rf "$OUT"; mkdir -p "$OUT"
cp -R "$SNAP/three" "$OUT/three"
RUN="$OUT/three"
mkdir -p "$RUN/results/reports"
sed "s|@ROOT@|$RUN|g" "$SNAP/config_template.json" > "$RUN/results/reports/post_analysis_config.json"
start=$(date +%s)
if [ "$ENGINE" = r ]; then
  (cd "$ROOT/src/telotale/resources/r_reference" && Rscript main_analysis_pipeline.R "$RUN/results/reports/post_analysis_config.json" three) > "$OUT/stdout.txt" 2>&1
else
  (cd "$ROOT" && "$PY" -m telotale.analysis.post_analysis "$RUN/results/reports/post_analysis_config.json" three) > "$OUT/stdout.txt" 2>&1
fi
echo "$ENGINE r_analysis done in $(( $(date +%s) - start )) s"
