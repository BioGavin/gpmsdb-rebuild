"""Summarize per-genome mass reproduction across a batch run."""

import argparse
import csv
from collections import Counter
from pathlib import Path

import batch_metadata
import build_annotation
import verify_reproduction

SUMMARY_HEADER = [
    "genome_id",
    "domain",
    "reference_tsv",
    "output_tsv",
    "reference_masses",
    "matched_masses",
    "unmatched_masses",
    "raw",
    "met-removed",
    "mature",
    "status",
    "error",
]


def summarize(rows, reference_dir, results_dir):
    reference_dir = Path(reference_dir)
    results_dir = Path(results_dir)
    summary = []

    for row in rows:
        genome_id = row["genome_id"]
        output_name = row["output_name"]
        output_path = results_dir / genome_id / output_name
        reference_path = reference_dir / row["reference_tsv"]
        reference_rows = build_annotation.read_reference(reference_path)

        result = {
            "genome_id": genome_id,
            "domain": row["domain"],
            "reference_tsv": row["reference_tsv"],
            "output_tsv": f"{genome_id}/{output_name}",
            "reference_masses": len(reference_rows),
            "matched_masses": 0,
            "unmatched_masses": len(reference_rows),
            "raw": 0,
            "met-removed": 0,
            "mature": 0,
            "status": "failed",
            "error": "",
        }

        if not output_path.is_file():
            result["error"] = f"missing output: {output_path}"
            summary.append(result)
            continue

        output_rows = verify_reproduction.read_rows(output_path)
        counts = Counter(row.get("type") for row in output_rows)
        unmatched = counts.get("", 0)
        problems = verify_reproduction.check(output_rows, reference_rows)
        if problems:
            status = "failed"
        elif unmatched:
            status = "partial"
        else:
            status = "ok"
        result.update(
            {
                "matched_masses": len(output_rows) - unmatched,
                "unmatched_masses": unmatched,
                "raw": counts.get("raw", 0),
                "met-removed": counts.get("met-removed", 0),
                "mature": counts.get("mature", 0),
                "status": status,
                "error": "; ".join(problems),
            }
        )
        summary.append(result)

    return summary


def write_summary(rows, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=SUMMARY_HEADER, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", required=True, type=Path)
    parser.add_argument("--genome-dir", required=True, type=Path)
    parser.add_argument("--reference-dir", required=True, type=Path)
    parser.add_argument("--results-dir", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--ext", default="fna")
    args = parser.parse_args(argv)

    try:
        metadata = batch_metadata.validate(
            batch_metadata.read_metadata(args.metadata),
            args.genome_dir,
            args.reference_dir,
            args.ext,
        )
    except ValueError as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")

    summary = summarize(metadata, args.reference_dir, args.results_dir)
    write_summary(summary, args.output)
    statuses = Counter(row["status"] for row in summary)
    line = (
        f"[summary] {statuses.get('ok', 0)}/{len(summary)} genomes fully reproduced"
    )
    if statuses.get("partial"):
        line += f", {statuses['partial']} partial"
    if statuses.get("failed"):
        line += f", {statuses['failed']} failed"
    print(f"{line}; wrote {args.output}")


if __name__ == "__main__":
    main()
