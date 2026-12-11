"""Run the SignalP and annotation stages for a batch of genomes."""

import argparse
import csv
import os
import subprocess
import sys
import threading
from pathlib import Path

from progress_bar import ProgressBar


def read_rows(path):
    rows = []
    with Path(path).open(newline="") as handle:
        for line_number, values in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if not values or not values[0].strip():
                continue
            if len(values) != 4:
                raise ValueError(
                    f"{path}:{line_number}: expected 4 columns, got {len(values)}"
                )
            genome_id, domain, reference_tsv, output_name = values
            rows.append(
                {
                    "genome_id": genome_id,
                    "domain": domain,
                    "reference_tsv": reference_tsv,
                    "output_name": output_name,
                }
            )
    return rows


def resolve_jobs(value):
    if value is None:
        value = os.environ.get("SIGNALP_JOBS") or "1"
    try:
        jobs = int(value)
    except ValueError:
        jobs = 0
    if jobs < 1:
        raise ValueError(f"SIGNALP_JOBS must be a positive integer, got {value!r}")
    return jobs


def run_pool(rows, jobs, work, label):
    total = len(rows)
    if total == 0:
        return []
    errors = []
    done = 0
    lock = threading.Lock()
    pending = iter(rows)
    bar = ProgressBar(label, total)

    def take_row():
        try:
            return next(pending)
        except StopIteration:
            return None

    def record(row, ok, message):
        nonlocal done
        done += 1
        if not ok:
            errors.append((row["genome_id"], message))
        bar.update(done, failed=len(errors), force=done == total)

    def worker():
        while True:
            row = take_row()
            if row is None:
                return
            ok, message = work(row)
            with lock:
                record(row, ok, message)

    threads = [
        threading.Thread(target=worker, daemon=True) for _ in range(min(jobs, total))
    ]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    bar.finish()
    return sorted(errors)


def write_failures(path, failures):
    path = Path(path)
    if not failures:
        if path.exists():
            path.unlink()
        return
    path.write_text("".join(f"{genome_id}\t{message}\n" for genome_id, message in failures))


def _run_script(script, arguments, log_path):
    with log_path.open("w") as log:
        result = subprocess.run(
            ["bash", str(script), *arguments],
            stdout=log,
            stderr=subprocess.STDOUT,
        )
    if result.returncode != 0:
        return False, f"{script.name} failed; see {log_path}"
    return True, "ok"


def run_signalp(row, *, dbtk_dir, results_dir, script_dir):
    genome_id = row["genome_id"]
    genome_out = Path(results_dir) / genome_id
    bin_dir = Path(dbtk_dir) / "bins" / genome_id

    if not (bin_dir / "genes.faa").is_file():
        return False, "dbtk output missing"

    logs = genome_out / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    return _run_script(
        Path(script_dir) / "02_signalp.sh",
        [str(dbtk_dir), str(genome_out / "signalp"), row["domain"], genome_id],
        logs / "02_signalp.log",
    )


def run_annotation(row, *, dbtk_dir, reference_dir, results_dir, script_dir):
    genome_id = row["genome_id"]
    genome_out = Path(results_dir) / genome_id
    bin_dir = Path(dbtk_dir) / "bins" / genome_id
    reference = Path(reference_dir) / row["reference_tsv"]
    output_tsv = genome_out / row["output_name"]

    logs = genome_out / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    return _run_script(
        Path(script_dir) / "03_annotation.sh",
        [
            str(bin_dir),
            str(genome_out / "signalp"),
            str(reference),
            str(output_tsv),
            row["domain"],
        ],
        logs / "03_annotation.log",
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", required=True, type=Path)
    parser.add_argument("--dbtk-dir", required=True, type=Path)
    parser.add_argument("--reference-dir", required=True, type=Path)
    parser.add_argument("--results-dir", required=True, type=Path)
    parser.add_argument(
        "--script-dir",
        type=Path,
        default=Path(__file__).resolve().parent,
    )
    parser.add_argument(
        "--jobs",
        help="number of genomes processed at once (default: $SIGNALP_JOBS or 1)",
    )
    args = parser.parse_args(argv)

    try:
        rows = read_rows(args.rows)
        jobs = resolve_jobs(args.jobs)
    except ValueError as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")

    args.results_dir.mkdir(parents=True, exist_ok=True)

    def signalp_work(row):
        return run_signalp(
            row,
            dbtk_dir=args.dbtk_dir,
            results_dir=args.results_dir,
            script_dir=args.script_dir,
        )

    def annotation_work(row):
        return run_annotation(
            row,
            dbtk_dir=args.dbtk_dir,
            reference_dir=args.reference_dir,
            results_dir=args.results_dir,
            script_dir=args.script_dir,
        )

    bacteria = sum(1 for row in rows if row["domain"] == "bacteria")
    print(
        f"[signalp] {len(rows)} genomes "
        f"({bacteria} bacteria, {len(rows) - bacteria} archaea), {jobs} workers",
        flush=True,
    )
    errors = run_pool(rows, jobs, signalp_work, label="signalp")

    failed_signalp = {genome_id for genome_id, _ in errors}
    pending = [row for row in rows if row["genome_id"] not in failed_signalp]
    skipped = len(rows) - len(pending)
    annotation_line = f"[annotation] {len(pending)} genomes"
    if skipped:
        annotation_line += f" ({skipped} skipped)"
    print(f"{annotation_line}, {jobs} workers", flush=True)
    errors += run_pool(pending, jobs, annotation_work, label="annotation")

    write_failures(args.results_dir / "failed_genomes.txt", errors)
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
