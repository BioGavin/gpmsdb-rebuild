#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 3 ] || [ "$#" -gt 4 ]; then
  echo "usage: $0 <genome_dir> <reference_tsv> <out_dir> [bacteria|archaea]" >&2
  exit 2
fi

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
GENOME_DIR=$1
REFERENCE=$2
OUT_DIR=$3
DOMAIN=${4:-bacteria}

mkdir -p "$OUT_DIR"
"$SCRIPT_DIR/01_dbtk.sh" "$GENOME_DIR" "$OUT_DIR/dbtk"
"$SCRIPT_DIR/02_signalp.sh" "$OUT_DIR/dbtk" "$OUT_DIR/signalp" "$DOMAIN"
"$SCRIPT_DIR/03_annotation.sh" \
  "$OUT_DIR/dbtk" "$OUT_DIR/signalp" "$REFERENCE" "$OUT_DIR/annotation.tsv" "$DOMAIN"

echo "Wrote $OUT_DIR/annotation.tsv"
