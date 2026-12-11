"""Augment the GPMsDB reference annotation table with sequence details."""

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

from dbtk_masses import load_dbtk_candidates, load_edge_candidates
from mass import load_mass_tables
from signalp_mature import combine_model_candidates

OUT_HEADER = ["mass_da", "annotation", "sequence_id", "seq", "type"]
MASS_DECIMALS = 6


def read_reference(path):
    rows = []
    with Path(path).open(newline="") as handle:
        for line_number, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if not row or not any(field.strip() for field in row):
                continue
            mass_text = row[0]
            try:
                float(mass_text)
            except ValueError as exc:
                raise ValueError(
                    f"invalid mass at {path}:{line_number}: {mass_text!r}"
                ) from exc
            annotation = "\t".join(row[1:])
            rows.append((mass_text, annotation))
    return rows


def _index(candidates):
    index = {}
    for candidate in candidates:
        index.setdefault(round(candidate.mass, MASS_DECIMALS), []).append(candidate)
    return index


def _choose(matches):
    """Pick one representative; identical sequences collapse, the rest sort."""
    representatives = {}
    for candidate in matches:
        current = representatives.get(candidate.sequence)
        key = (candidate.sequence_id, candidate.source, candidate.kind)
        if current is None or key < (
            current.sequence_id,
            current.source,
            current.kind,
        ):
            representatives[candidate.sequence] = candidate
    return min(
        representatives.values(),
        key=lambda c: (c.sequence_id, c.source, c.kind),
    )


def build_rows(reference_rows, candidates, fallbacks=()):
    index = _index(candidates)
    fallback_index = _index(fallbacks)

    rows = []
    for mass_text, annotation in reference_rows:
        key = round(float(mass_text), MASS_DECIMALS)
        matches = index.get(key)
        if not matches:
            matches = fallback_index.get(key, [])
        if not matches:
            rows.append(
                {
                    "mass_da": mass_text,
                    "annotation": annotation,
                    "sequence_id": "",
                    "seq": "",
                    "type": "",
                }
            )
            continue
        candidate = _choose(matches)
        rows.append(
            {
                "mass_da": mass_text,
                "annotation": annotation,
                "sequence_id": candidate.sequence_id,
                "seq": candidate.sequence,
                "type": candidate.kind,
            }
        )
    return rows


def write_rows(rows, out_path):
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=OUT_HEADER, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def resolve_mw_py(path):
    if path:
        return Path(path)
    import GPMsDB_dbtk.mw as mw

    return Path(mw.__file__)


def discover_mature_fastas(signalp_dir, domain):
    models = ("g+", "g-") if domain == "bacteria" else ("arch",)
    model_fastas = []
    for model in models:
        paths = sorted(Path(signalp_dir).glob(f"*/{model}_mature.fasta"))
        if not paths:
            flat = Path(signalp_dir) / f"{model}_mature.fasta"
            if flat.is_file():
                paths = [flat]
        if not paths:
            raise FileNotFoundError(
                f"no {model}_mature.fasta found under {signalp_dir}"
            )
        model_fastas.extend((model, path) for path in paths)
    return model_fastas


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dbtk-dir", required=True, type=Path)
    parser.add_argument("--signalp-dir", required=True, type=Path)
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--domain", choices=("bacteria", "archaea"), default="bacteria"
    )
    parser.add_argument("--mw-py", type=Path, help="GPMsDB_dbtk/mw.py path")
    args = parser.parse_args(argv)

    average, _ = load_mass_tables(resolve_mw_py(args.mw_py))
    dbtk_candidates = load_dbtk_candidates(args.dbtk_dir)
    edge_candidates = load_edge_candidates(args.dbtk_dir, average)
    mature_candidates = combine_model_candidates(
        discover_mature_fastas(args.signalp_dir, args.domain), average
    )
    rows = build_rows(
        read_reference(args.reference),
        dbtk_candidates + mature_candidates,
        fallbacks=edge_candidates,
    )
    write_rows(rows, args.out)

    counts = Counter(row["type"] for row in rows)
    message = (
        f"Wrote {len(rows)} rows to {args.out} "
        f"({counts['raw']} raw, {counts['met-removed']} met-removed, "
        f"{counts['mature']} mature"
    )
    unmatched = counts.get("", 0)
    if unmatched:
        message += f", {unmatched} unmatched"
    print(f"{message})")


if __name__ == "__main__":
    _argv = sys.argv[1:]
    main(_argv)
