from pathlib import Path

import pytest

import batch_metadata

DATA = Path(__file__).resolve().parents[1] / "data"


def write_table(tmp_path, rows, header="genome_id\tdomain\treference_tsv"):
    genome_dir = tmp_path / "genomes"
    reference_dir = tmp_path / "reference"
    genome_dir.mkdir()
    reference_dir.mkdir()
    (genome_dir / "G1.fna").write_text(">seq\nACGT\n")
    (reference_dir / "G1_annotation.tsv").write_text("100\t\n")
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(header + "\n" + "\n".join(rows) + "\n")
    return metadata, genome_dir, reference_dir


def test_output_name_inserts_seq_before_extension():
    assert (
        batch_metadata.output_name("GCA_000006155.2_annotation.tsv")
        == "GCA_000006155.2_annotation_seq.tsv"
    )


def test_repository_metadata_is_valid():
    rows = batch_metadata.validate(
        batch_metadata.read_metadata(DATA / "genome_metadata.tsv"),
        DATA / "genomes",
        DATA / "reference",
        "fna",
    )

    assert [row["genome_id"] for row in rows] == [
        "GCA_000006155.2_ASM615v2_genomic",
        "GCA_000007185.1_genomic",
    ]
    assert rows[0]["domain"] == "bacteria"
    assert rows[1]["domain"] == "archaea"
    assert rows[1]["output_name"] == "GCA_000007185.1_annotation_seq.tsv"


def test_validate_rejects_invalid_domain(tmp_path):
    metadata, genome_dir, reference_dir = write_table(
        tmp_path, ["G1\teukaryote\tG1_annotation.tsv"]
    )

    with pytest.raises(ValueError, match="invalid domain"):
        batch_metadata.validate(
            batch_metadata.read_metadata(metadata), genome_dir, reference_dir
        )


def test_validate_rejects_fasta_without_metadata(tmp_path):
    metadata, genome_dir, reference_dir = write_table(
        tmp_path, ["G1\tbacteria\tG1_annotation.tsv"]
    )
    (genome_dir / "G2.fna").write_text(">seq\nACGT\n")

    with pytest.raises(ValueError, match="G2"):
        batch_metadata.validate(
            batch_metadata.read_metadata(metadata), genome_dir, reference_dir
        )


def test_validate_rejects_missing_reference(tmp_path):
    metadata, genome_dir, reference_dir = write_table(
        tmp_path, ["G1\tbacteria\tmissing.tsv"]
    )

    with pytest.raises(ValueError, match="reference"):
        batch_metadata.validate(
            batch_metadata.read_metadata(metadata), genome_dir, reference_dir
        )
