#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 2 ]; then
  echo "usage: $0 <genome_dir> <out_dir>" >&2
  exit 2
fi

GENOME_DIR=$1
OUT_DIR=$2
DBTK_ENV=${DBTK_ENV-gpmsdb-dbtk}
THREADS=${THREADS:-4}
GENOME_EXT=${GENOME_EXT:-fna}
: "${GPMSDB_PATH:?set GPMSDB_PATH to the GPMsDB reference data directory}"

mkdir -p "$OUT_DIR"
if [ -n "$DBTK_ENV" ]; then
  conda run -n "$DBTK_ENV" env GPMsDB_PATH="$GPMSDB_PATH" \
    GPMsDB_dbtk genome_wf "$GENOME_DIR" "$OUT_DIR" -x "$GENOME_EXT" -t "$THREADS"
else
  GPMsDB_PATH="$GPMSDB_PATH" \
    GPMsDB_dbtk genome_wf "$GENOME_DIR" "$OUT_DIR" -x "$GENOME_EXT" -t "$THREADS"
fi
