#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 3 ] || [ "$#" -gt 4 ]; then
  echo "usage: $0 <dbtk_out_dir> <signalp_out_dir> <bacteria|archaea> [genome_id]" >&2
  exit 2
fi

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DBTK_DIR=$1
SIGNALP_DIR=$2
DOMAIN=$3
GENOME_ID=${4:-}
SIGNALP_ENV=${SIGNALP_ENV-signalp5}
FORCE=${FORCE:-0}

case "$DOMAIN" in
  bacteria) MODELS=("g+:gram+" "g-:gram-") ;;
  archaea) MODELS=("arch:arch") ;;
  *)
    echo "unknown domain: $DOMAIN" >&2
    exit 2
    ;;
esac

shopt -s nullglob
if [ -n "$GENOME_ID" ]; then
  genes_files=("$DBTK_DIR/bins/$GENOME_ID/genes.faa")
else
  genes_files=("$DBTK_DIR"/bins/*/genes.faa)
fi
if [ "${#genes_files[@]}" -eq 0 ] || [ ! -f "${genes_files[0]}" ]; then
  echo "no genes.faa found for ${GENOME_ID:-any genome} under $DBTK_DIR/bins" >&2
  exit 1
fi

for genes in "${genes_files[@]}"; do
  genome=$(basename "$(dirname "$genes")")
  out="$SIGNALP_DIR/$genome"
  mkdir -p "$out"
  for pair in "${MODELS[@]}"; do
    prefix=${pair%%:*}
    org=${pair#*:}
    if [ "$FORCE" != "1" ] && \
        python3 "$SCRIPT_DIR/resume.py" signalp-complete "$out" "$prefix"; then
      echo "[signalp] $genome $prefix: already complete, skipping"
      continue
    fi
    if [ -n "$SIGNALP_ENV" ]; then
      conda run -n "$SIGNALP_ENV" signalp -fasta "$genes" -mature -org "$org" \
        -prefix "$out/$prefix"
    else
      signalp -fasta "$genes" -mature -org "$org" -prefix "$out/$prefix"
    fi
    printf 'ok\n' > "$out/$prefix.done"
  done
done
