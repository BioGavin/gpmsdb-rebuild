"""Completion checks for resuming an interrupted batch run."""

import argparse
import csv
import sys
from pathlib import Path

import build_annotation
import dbtk_masses
import verify_reproduction

DBTK_MARKER = ".dbtk.done"


def _remove_marker(bin_dir):
    marker = Path(bin_dir) / DBTK_MARKER
    if marker.exists():
        marker.unlink()


def dbtk_bin_complete(bin_dir, mark=False):
    bin_dir = Path(bin_dir)
    genes = bin_dir / "genes.faa"
    mw_txt = bin_dir / "mw.txt"
    mw_s = bin_dir / "mw_s.txt"
    marker = bin_dir / DBTK_MARKER

    if not genes.is_file() or genes.stat().st_size == 0:
        _remove_marker(bin_dir)
        return False

    if marker.is_file():
        if mw_txt.is_file() and mw_txt.stat().st_size > 0 and mw_s.is_file():
            return True
        _remove_marker(bin_dir)
        return False

    try:
        dbtk_masses.load_dbtk_candidates(bin_dir)
    except (OSError, ValueError):
        _remove_marker(bin_dir)
        return False
    if mark:
        marker.write_text("ok\n")
    return True


def pending_dbtk(genome_dir, dbtk_dir, ext="fna", force=False):
    genome_dir = Path(genome_dir)
    dbtk_dir = Path(dbtk_dir)
    pending = []
    for fasta in sorted(genome_dir.glob(f"*.{ext}")):
        bin_dir = dbtk_dir / "bins" / fasta.stem
        if force:
            _remove_marker(bin_dir)
            pending.append(fasta)
        elif not dbtk_bin_complete(bin_dir, mark=True):
            pending.append(fasta)
    return pending


def signalp_model_complete(out_dir, prefix):
    out_dir = Path(out_dir)
    marker = out_dir / f"{prefix}.done"
    summary = out_dir / f"{prefix}_summary.signalp5"
    mature = out_dir / f"{prefix}_mature.fasta"
    return (
        marker.is_file()
        and summary.is_file()
        and summary.stat().st_size > 0
        and mature.is_file()
    )


def annotation_complete(out_tsv, reference):
    out_tsv = Path(out_tsv)
    if not out_tsv.is_file() or out_tsv.stat().st_size == 0:
        return False
    try:
        rows = verify_reproduction.read_rows(out_tsv)
        reference_rows = build_annotation.read_reference(reference)
    except (OSError, ValueError, csv.Error):
        return False
    return not verify_reproduction.check(rows, reference_rows)


def merge_peak_list(old, new, out):
    """Merge dbtk peak lists by genome id; rows from `new` win."""
    paths = [Path(path) for path in (old, new) if path]
    rows = {}
    header = None
    for path in paths:
        if not path.is_file():
            continue
        with path.open(newline="") as handle:
            reader = csv.reader(handle, delimiter="\t")
            file_header = next(reader, None)
            if file_header:
                header = file_header
            for row in reader:
                if row:
                    rows[row[0]] = row
    if header is None:
        return

    out = Path(out)
    tmp = out.with_name(out.name + ".tmp")
    with tmp.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for genome_id in sorted(rows):
            writer.writerow(rows[genome_id])
    tmp.replace(out)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    pending = sub.add_parser("pending-dbtk", help="list genomes without a valid bin")
    pending.add_argument("--genome-dir", required=True, type=Path)
    pending.add_argument("--dbtk-dir", required=True, type=Path)
    pending.add_argument("--ext", default="fna")
    pending.add_argument("--force", action="store_true")

    bin_check = sub.add_parser("dbtk-bin-complete")
    bin_check.add_argument("bin_dir", type=Path)

    signalp_check = sub.add_parser("signalp-complete")
    signalp_check.add_argument("out_dir", type=Path)
    signalp_check.add_argument("prefix")

    annotation_check = sub.add_parser("annotation-complete")
    annotation_check.add_argument("--out", required=True, type=Path)
    annotation_check.add_argument("--reference", required=True, type=Path)

    merge = sub.add_parser("merge-peak-list")
    merge.add_argument("--old", type=Path)
    merge.add_argument("--new", required=True, type=Path)
    merge.add_argument("--out", required=True, type=Path)

    args = parser.parse_args(argv)

    if args.command == "pending-dbtk":
        for fasta in pending_dbtk(
            args.genome_dir, args.dbtk_dir, args.ext, force=args.force
        ):
            print(fasta.resolve())
        return 0
    if args.command == "dbtk-bin-complete":
        return 0 if dbtk_bin_complete(args.bin_dir, mark=True) else 1
    if args.command == "signalp-complete":
        return 0 if signalp_model_complete(args.out_dir, args.prefix) else 1
    if args.command == "annotation-complete":
        return 0 if annotation_complete(args.out, args.reference) else 1
    if args.command == "merge-peak-list":
        merge_peak_list(args.old, args.new, args.out)
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
