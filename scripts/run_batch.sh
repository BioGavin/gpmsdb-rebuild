#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 4 ]; then
  echo "usage: $0 <genome_dir> <reference_dir> <metadata_tsv> <results_dir>" >&2
  exit 2
fi

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
GENOME_DIR=$1
REFERENCE_DIR=$2
METADATA=$3
RESULTS_DIR=$4
GENOME_EXT=${GENOME_EXT:-fna}
: "${GPMSDB_PATH:?set GPMSDB_PATH to the GPMsDB reference data directory}"

mkdir -p "$RESULTS_DIR"
rows_file="$RESULTS_DIR/.batch_rows.tsv"
trap 'rm -f "$rows_file"' EXIT

python3 "$SCRIPT_DIR/batch_metadata.py" \
  --metadata "$METADATA" \
  --genome-dir "$GENOME_DIR" \
  --reference-dir "$REFERENCE_DIR" \
  --ext "$GENOME_EXT" > "$rows_file"

echo "[batch] running dbtk on $GENOME_DIR"
dbtk_status=0
if ! "$SCRIPT_DIR/01_dbtk.sh" "$GENOME_DIR" "$RESULTS_DIR/dbtk" \
    > "$RESULTS_DIR/dbtk.log" 2>&1; then
  echo "[batch] dbtk failed; see $RESULTS_DIR/dbtk.log" >&2
  dbtk_status=1
fi

failures=0
while IFS=$'\t' read -r genome_id domain reference_tsv output_name; do
  [ -n "$genome_id" ] || continue
  genome_out="$RESULTS_DIR/$genome_id"
  mkdir -p "$genome_out/logs"
  bin_dir="$RESULTS_DIR/dbtk/bins/$genome_id"

  if [ ! -f "$bin_dir/genes.faa" ]; then
    echo "[batch] $genome_id: dbtk output missing" >&2
    failures=$((failures + 1))
    continue
  fi

  if ! "$SCRIPT_DIR/02_signalp.sh" "$RESULTS_DIR/dbtk" "$genome_out/signalp" \
      "$domain" "$genome_id" > "$genome_out/logs/02_signalp.log" 2>&1; then
    echo "[batch] $genome_id: SignalP failed; see $genome_out/logs/02_signalp.log" >&2
    failures=$((failures + 1))
    continue
  fi

  if ! "$SCRIPT_DIR/03_annotation.sh" "$bin_dir" "$genome_out/signalp" \
      "$REFERENCE_DIR/$reference_tsv" "$genome_out/$output_name" "$domain" \
      > "$genome_out/logs/03_annotation.log" 2>&1; then
    echo "[batch] $genome_id: annotation failed; see $genome_out/logs/03_annotation.log" >&2
    failures=$((failures + 1))
    continue
  fi

  echo "[batch] $genome_id: ok -> $genome_out/$output_name"
done < "$rows_file"

python3 "$SCRIPT_DIR/summarize_batch.py" \
  --metadata "$METADATA" \
  --genome-dir "$GENOME_DIR" \
  --reference-dir "$REFERENCE_DIR" \
  --results-dir "$RESULTS_DIR" \
  --output "$RESULTS_DIR/reproduction_summary.tsv" \
  --ext "$GENOME_EXT"

if [ "$failures" -gt 0 ] || [ "$dbtk_status" -ne 0 ]; then
  echo "[batch] completed with failures: $failures genome(s)" >&2
  exit 1
fi
echo "[batch] all genomes reproduced; summary: $RESULTS_DIR/reproduction_summary.tsv"
