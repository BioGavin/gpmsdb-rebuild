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
  echo "[batch] completed with failures; see logs under $RESULTS_DIR" >&2
  exit 1
fi
echo "[batch] all genomes reproduced; summary: $RESULTS_DIR/reproduction_summary.tsv"
