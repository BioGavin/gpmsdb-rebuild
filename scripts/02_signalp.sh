#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 3 ]; then
  echo "usage: $0 <dbtk_out_dir> <signalp_out_dir> <bacteria|archaea>" >&2
  exit 2
fi

DBTK_DIR=$1
SIGNALP_DIR=$2
DOMAIN=$3
SIGNALP_ENV=${SIGNALP_ENV-signalp5}

case "$DOMAIN" in
  bacteria) MODELS=("g+:gram+" "g-:gram-") ;;
  archaea) MODELS=("arch:arch") ;;
  *)
    echo "unknown domain: $DOMAIN" >&2
    exit 2
    ;;
esac

shopt -s nullglob
genes_files=("$DBTK_DIR"/bins/*/genes.faa)
if [ "${#genes_files[@]}" -eq 0 ]; then
  echo "no genes.faa found under $DBTK_DIR/bins" >&2
  exit 1
fi

for genes in "${genes_files[@]}"; do
  genome=$(basename "$(dirname "$genes")")
  out="$SIGNALP_DIR/$genome"
  mkdir -p "$out"
  for pair in "${MODELS[@]}"; do
    prefix=${pair%%:*}
    org=${pair#*:}
    if [ -n "$SIGNALP_ENV" ]; then
      conda run -n "$SIGNALP_ENV" signalp -fasta "$genes" -mature -org "$org" \
        -prefix "$out/$prefix"
    else
      signalp -fasta "$genes" -mature -org "$org" -prefix "$out/$prefix"
    fi
  done
done
