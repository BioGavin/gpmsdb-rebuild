"""Verify a rebuilt annotation table against the original GPMsDB table."""

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

import build_annotation

VALID_TYPES = {"raw", "met-removed", "mature"}


def read_rows(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parse_expected(text):
    counts = {}
    for part in text.split(","):
        kind, value = part.split("=", 1)
        counts[kind.strip()] = int(value)
    return counts


def _is_unmatched(row):
    return not (row.get("sequence_id") or row.get("seq") or row.get("type"))


def check(rows, reference, expected_counts=None):
    problems = []
    if len(rows) != len(reference):
        problems.append(
            f"row count differs: rebuilt={len(rows)} reference={len(reference)}"
        )

    for index, (row, (mass_text, _)) in enumerate(zip(rows, reference), 1):
        if row.get("mass_da") != mass_text:
            problems.append(
                f"row {index}: mass {row.get('mass_da')!r} != reference {mass_text!r}"
            )
        if _is_unmatched(row):
            continue
        if row.get("type") not in VALID_TYPES:
            problems.append(f"row {index}: unknown type {row.get('type')!r}")
        if not row.get("sequence_id") or not row.get("seq"):
            problems.append(f"row {index}: missing sequence_id or seq")

    for index, (mass_text, _) in enumerate(reference[len(rows):], len(rows) + 1):
        problems.append(f"row {index}: missing rebuilt row for reference mass {mass_text}")
    for index, row in enumerate(rows[len(reference):], len(reference) + 1):
        problems.append(f"row {index}: extra rebuilt row for mass {row.get('mass_da')}")

    counts = Counter(row.get("type") for row in rows)
    for kind, expected in (expected_counts or {}).items():
        if counts.get(kind, 0) != expected:
            problems.append(f"type {kind}: {counts.get(kind, 0)} != {expected}")
    return problems


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuilt", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument(
        "--expect", help="comma-separated type counts, e.g. raw=1221,mature=138"
    )
    args = parser.parse_args(argv)

    rows = read_rows(args.rebuilt)
    reference = build_annotation.read_reference(args.reference)
    expected = parse_expected(args.expect) if args.expect else None
    problems = check(rows, reference, expected)

    counts = Counter(row.get("type") for row in rows)
    display = {kind: count for kind, count in counts.items() if kind}
    if counts.get(""):
        display["unmatched"] = counts[""]
    print(f"{len(rows)} rows: {display}")
    if problems:
        for problem in problems:
            print(problem, file=sys.stderr)
        return 1
    print("OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
