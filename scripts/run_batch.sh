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
FORCE=${FORCE:-0}
export FORCE
: "${GPMSDB_PATH:?set GPMSDB_PATH to the GPMsDB reference data directory}"

mkdir -p "$RESULTS_DIR"
rows_file="$RESULTS_DIR/.batch_rows.tsv"
pending_file="$RESULTS_DIR/.dbtk_pending.txt"
stage_dir=""
peak_old=""
cleanup() {
  status=$?
  rm -f "$rows_file" "$pending_file" "$peak_old" 2>/dev/null || true
  if [ -n "$stage_dir" ]; then
    rm -rf "$stage_dir" 2>/dev/null || true
  fi
  exit "$status"
}
trap cleanup EXIT

python3 "$SCRIPT_DIR/batch_metadata.py" \
  --metadata "$METADATA" \
  --genome-dir "$GENOME_DIR" \
  --reference-dir "$REFERENCE_DIR" \
  --ext "$GENOME_EXT" > "$rows_file"

force_arg=""
if [ "$FORCE" = "1" ]; then
  force_arg="--force"
fi
python3 "$SCRIPT_DIR/resume.py" pending-dbtk \
  --genome-dir "$GENOME_DIR" \
  --dbtk-dir "$RESULTS_DIR/dbtk" \
  --ext "$GENOME_EXT" $force_arg > "$pending_file"

dbtk_status=0
if [ -s "$pending_file" ]; then
  pending_count=$(wc -l < "$pending_file" | tr -d ' ')
  echo "[batch] running dbtk on $pending_count pending genome(s)"
  stage_dir=$(mktemp -d "${TMPDIR:-/tmp}/gpmsdb-dbtk.XXXXXX")
  while IFS= read -r fasta; do
    [ -n "$fasta" ] && ln -s "$fasta" "$stage_dir/"
  done < "$pending_file"

  peak_list="$RESULTS_DIR/dbtk/peak_list_genomes.tsv"
  if [ -f "$peak_list" ]; then
    peak_old="$RESULTS_DIR/.peak_list_prev.tsv"
    cp "$peak_list" "$peak_old"
  fi

  if ! "$SCRIPT_DIR/01_dbtk.sh" "$stage_dir" "$RESULTS_DIR/dbtk" \
      > "$RESULTS_DIR/dbtk.log" 2>&1; then
    echo "[batch] dbtk failed; see $RESULTS_DIR/dbtk.log" >&2
    dbtk_status=1
  fi
  rm -rf "$stage_dir"
  stage_dir=""

  if [ -n "$peak_old" ]; then
    python3 "$SCRIPT_DIR/resume.py" merge-peak-list \
      --old "$peak_old" --new "$peak_list" --out "$peak_list"
    rm -f "$peak_old"
    peak_old=""
  fi
else
  echo "[batch] dbtk: all genomes already complete"
fi

failures=0
while IFS=$'\t' read -r genome_id domain reference_tsv output_name; do
  [ -n "$genome_id" ] || continue
  genome_out="$RESULTS_DIR/$genome_id"
  mkdir -p "$genome_out/logs"
  bin_dir="$RESULTS_DIR/dbtk/bins/$genome_id"

  if ! python3 "$SCRIPT_DIR/resume.py" dbtk-bin-complete "$bin_dir"; then
    echo "[batch] $genome_id: dbtk output missing or incomplete" >&2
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
