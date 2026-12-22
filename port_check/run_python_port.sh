#!/bin/bash
# Run the Python port of NanoTel.R on each test barcode with the same arguments the
# GUI uses for the "Lab default" human profile (untrimmed, 1 mismatch, no TVRs,
# mapping on). Output: $OUT/<barcode>/ plus timing in $OUT/timing.tsv.
#
# Usage: bash port_check/run_python_port.sh <fastq_pass dir> <output dir> [barcode ...]
set -euo pipefail

IN="$1"; OUT="$2"; shift 2
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PY="${PYTHON:-$ROOT/.venv/bin/python}"
mkdir -p "$OUT/logs"
[ -f "$OUT/timing.tsv" ] || printf 'barcode\tengine\tseconds\n' > "$OUT/timing.tsv"

BARCODES=("$@")
if [ ${#BARCODES[@]} -eq 0 ]; then
  for d in "$IN"/barcode*; do BARCODES+=("$(basename "$d")"); done
fi

for bc in "${BARCODES[@]}"; do
  rm -rf "$OUT/$bc"; mkdir -p "$OUT/$bc"
  start=$(date +%s)
  (cd "$ROOT" && "$PY" -m dorado_workflow.nanotel_port \
    -i "$IN/$bc" \
    --save_path "$OUT/$bc" \
    --log_path "$OUT/logs/nanotel_$bc.log" \
    --patterns CCCTAA \
    --tsq_pattern AACCGC \
    --min_density 0.75 \
    --max_telomere_start 134 \
    --max_edge_distance 134 \
    --max_mismatch 1 \
    --short_telomere_threshold_bp 2000 \
    --analysis \
    --subtelomeric_output "$OUT/$bc/subtelomeric_$bc.fasta" \
    --organism human) \
    > "$OUT/logs/stdout_$bc.txt" 2>&1
  end=$(date +%s)
  printf '%s\tPython\t%s\n' "$bc" "$((end - start))" >> "$OUT/timing.tsv"
  echo "$bc done in $((end - start)) s"
done
