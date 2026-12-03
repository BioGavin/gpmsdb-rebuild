"""Read and validate the per-genome batch metadata table."""

import argparse
import csv
from pathlib import Path

METADATA_COLUMNS = ("genome_id", "domain", "reference_tsv")
VALID_DOMAINS = {"bacteria", "archaea"}


def output_name(reference_tsv):
    return f"{Path(reference_tsv).stem}_seq.tsv"


def read_metadata(path):
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None:
            raise ValueError(f"metadata table is empty: {path}")
        missing = set(METADATA_COLUMNS) - set(reader.fieldnames)
        if missing:
            raise ValueError(
                f"metadata table missing columns: {', '.join(sorted(missing))}"
            )
        rows = []
        for line_number, row in enumerate(reader, 2):
            values = {
                column: (row.get(column) or "").strip()
                for column in METADATA_COLUMNS
            }
            if not any(values.values()):
                continue
            values["line"] = line_number
            rows.append(values)
    return rows


def validate(rows, genome_dir, reference_dir, ext="fna"):
    genome_dir = Path(genome_dir)
    reference_dir = Path(reference_dir)
    problems = []
    seen = set()
    validated = []
    fasta_stems = {path.stem for path in genome_dir.glob(f"*.{ext}")}

    for row in rows:
        genome_id = row["genome_id"]
        domain = row["domain"].lower()
        reference_tsv = row["reference_tsv"]
        line = row.get("line", "?")

        if not genome_id:
            problems.append(f"line {line}: empty genome_id")
            continue
        if genome_id in seen:
            problems.append(f"line {line}: duplicate genome_id: {genome_id}")
            continue
        seen.add(genome_id)

        if domain not in VALID_DOMAINS:
            problems.append(f"{genome_id}: invalid domain {row['domain']!r}")
        if not reference_tsv:
            problems.append(f"{genome_id}: empty reference_tsv")

        fasta = genome_dir / f"{genome_id}.{ext}"
        if not fasta.is_file():
            problems.append(f"{genome_id}: genome FASTA not found: {fasta}")
        reference = reference_dir / reference_tsv if reference_tsv else None
        if reference is not None and not reference.is_file():
            problems.append(f"{genome_id}: reference TSV not found: {reference}")

        validated.append(
            {
                "genome_id": genome_id,
                "domain": domain,
                "reference_tsv": reference_tsv,
                "output_name": output_name(reference_tsv) if reference_tsv else "",
            }
        )

    missing_metadata = sorted(fasta_stems - seen)
    if missing_metadata:
        problems.append(
            f"FASTAs without metadata rows: {', '.join(missing_metadata)}"
        )
    if problems:
        raise ValueError("\n".join(problems))
    return validated


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", required=True, type=Path)
    parser.add_argument("--genome-dir", required=True, type=Path)
    parser.add_argument("--reference-dir", required=True, type=Path)
    parser.add_argument("--ext", default="fna")
    args = parser.parse_args(argv)

    try:
        rows = validate(
            read_metadata(args.metadata),
            args.genome_dir,
            args.reference_dir,
            args.ext,
        )
    except ValueError as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")

    for row in rows:
        print(
            "\t".join(
                [
                    row["genome_id"],
                    row["domain"],
                    row["reference_tsv"],
                    row["output_name"],
                ]
            )
        )


if __name__ == "__main__":
    main()
