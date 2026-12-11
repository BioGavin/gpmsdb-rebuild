#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 4 ] || [ "$#" -gt 5 ]; then
  echo "usage: $0 <dbtk_out_dir> <signalp_out_dir> <reference_tsv> <out_tsv> [bacteria|archaea]" >&2
  exit 2
fi

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DBTK_DIR=$1
SIGNALP_DIR=$2
REFERENCE=$3
OUT_TSV=$4
DOMAIN=${5:-bacteria}
DBTK_ENV=${DBTK_ENV-gpmsdb-dbtk}
FORCE=${FORCE:-0}

if [ "$FORCE" != "1" ] && python3 "$SCRIPT_DIR/resume.py" annotation-complete \
    --out "$OUT_TSV" --reference "$REFERENCE"; then
  echo "[annotation] already complete: $OUT_TSV"
  exit 0
fi

: "${GPMSDB_PATH:?set GPMSDB_PATH to the GPMsDB reference data directory}"

if [ -n "$DBTK_ENV" ]; then
  MW_PY=$(conda run -n "$DBTK_ENV" env GPMsDB_PATH="$GPMSDB_PATH" \
    python -c 'import GPMsDB_dbtk.mw as m; print(m.__file__)')
  conda run -n "$DBTK_ENV" python "$SCRIPT_DIR/build_annotation.py" \
    --dbtk-dir "$DBTK_DIR" --signalp-dir "$SIGNALP_DIR" \
    --reference "$REFERENCE" --out "$OUT_TSV" --domain "$DOMAIN" --mw-py "$MW_PY"
  conda run -n "$DBTK_ENV" python "$SCRIPT_DIR/verify_reproduction.py" \
    --rebuilt "$OUT_TSV" --reference "$REFERENCE"
else
  MW_PY=$(GPMsDB_PATH="$GPMSDB_PATH" \
    python3 -c 'import GPMsDB_dbtk.mw as m; print(m.__file__)')
  python3 "$SCRIPT_DIR/build_annotation.py" \
    --dbtk-dir "$DBTK_DIR" --signalp-dir "$SIGNALP_DIR" \
    --reference "$REFERENCE" --out "$OUT_TSV" --domain "$DOMAIN" --mw-py "$MW_PY"
  python3 "$SCRIPT_DIR/verify_reproduction.py" \
    --rebuilt "$OUT_TSV" --reference "$REFERENCE"
fi
