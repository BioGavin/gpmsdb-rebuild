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

genome_count=$(wc -l < "$rows_file")
echo "[dbtk] $genome_count genomes to process (threads=${THREADS:-4})"
dbtk_status=0
"$SCRIPT_DIR/01_dbtk.sh" "$GENOME_DIR" "$RESULTS_DIR/dbtk" \
  > "$RESULTS_DIR/dbtk.log" 2>&1 &
dbtk_pid=$!
if ! python3 "$SCRIPT_DIR/dbtk_progress.py" \
    --rows "$rows_file" \
    --bins "$RESULTS_DIR/dbtk/bins" \
    --pid "$dbtk_pid"; then
  echo "[dbtk] progress watcher failed; continuing" >&2
fi
if ! wait "$dbtk_pid"; then
  echo "[dbtk] failed; see $RESULTS_DIR/dbtk.log" >&2
  dbtk_status=1
fi

stage_status=0
if ! python3 "$SCRIPT_DIR/parallel_batch.py" \
    --rows "$rows_file" \
    --dbtk-dir "$RESULTS_DIR/dbtk" \
    --reference-dir "$REFERENCE_DIR" \
    --results-dir "$RESULTS_DIR"; then
  stage_status=1
fi

python3 "$SCRIPT_DIR/summarize_batch.py" \
  --metadata "$METADATA" \
  --genome-dir "$GENOME_DIR" \
  --reference-dir "$REFERENCE_DIR" \
  --results-dir "$RESULTS_DIR" \
  --output "$RESULTS_DIR/reproduction_summary.tsv" \
  --ext "$GENOME_EXT"

if [ "$stage_status" -ne 0 ] || [ "$dbtk_status" -ne 0 ]; then
  echo "[run] completed with failures; see $RESULTS_DIR/failed_genomes.txt" >&2
  exit 1
fi
echo "[run] all genomes reproduced"
