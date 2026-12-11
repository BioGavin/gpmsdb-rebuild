from pathlib import Path

import build_annotation
import summarize_batch
from dbtk_masses import load_dbtk_candidates
from mass import load_mass_tables
from signalp_mature import combine_model_candidates

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
BIN_DIR = DATA / "demo" / "dbtk" / "bins" / "GCA_000006155.2_ASM615v2_genomic"
SIGNALP_DIR = DATA / "demo" / "signalp"
REFERENCE = DATA / "reference" / "GCA_000006155.2_annotation.tsv"
MASS_FIXTURE = ROOT / "tests" / "fixtures" / "amino_acid_masses.py"


def build_bacteria_output(results_dir):
    average, _ = load_mass_tables(MASS_FIXTURE)
    candidates = load_dbtk_candidates(BIN_DIR) + combine_model_candidates(
        [
            ("g+", SIGNALP_DIR / "g+_mature.fasta"),
            ("g-", SIGNALP_DIR / "g-_mature.fasta"),
        ],
        average,
    )
    rows = build_annotation.build_rows(
        build_annotation.read_reference(REFERENCE), candidates
    )
    output = (
        results_dir
        / "GCA_000006155.2_ASM615v2_genomic"
        / "GCA_000006155.2_annotation_seq.tsv"
    )
    build_annotation.write_rows(rows, output)
    return output


def test_summarize_reports_ok_for_a_reproduced_genome(tmp_path):
    build_bacteria_output(tmp_path / "results")
    metadata = [
        {
            "genome_id": "GCA_000006155.2_ASM615v2_genomic",
            "domain": "bacteria",
            "reference_tsv": "GCA_000006155.2_annotation.tsv",
            "output_name": "GCA_000006155.2_annotation_seq.tsv",
        }
    ]

    summary = summarize_batch.summarize(
        metadata, DATA / "reference", tmp_path / "results"
    )

    row = summary[0]
    assert row["status"] == "ok"
    assert row["reference_masses"] == 1855
    assert row["matched_masses"] == 1855
    assert row["unmatched_masses"] == 0
    assert (row["raw"], row["met-removed"], row["mature"]) == (1221, 496, 138)


def test_summarize_reports_missing_output(tmp_path):
    metadata = [
        {
            "genome_id": "GCA_000007185.1_genomic",
            "domain": "archaea",
            "reference_tsv": "GCA_000007185.1_annotation.tsv",
            "output_name": "GCA_000007185.1_annotation_seq.tsv",
        }
    ]

    summary = summarize_batch.summarize(
        metadata, DATA / "reference", tmp_path / "results"
    )

    row = summary[0]
    assert row["status"] == "failed"
    assert "missing output" in row["error"]
    assert row["reference_masses"] == 372
    assert row["matched_masses"] == 0


def test_summarize_marks_unmatched_masses_as_partial(tmp_path):
    reference_dir = tmp_path / "reference"
    reference_dir.mkdir()
    (reference_dir / "G1_annotation.tsv").write_text("1.0\ta\n2.0\tb\n")
    results_dir = tmp_path / "results"
    genome_dir = results_dir / "G1"
    genome_dir.mkdir(parents=True)
    (genome_dir / "G1_seq.tsv").write_text(
        "mass_da\tannotation\tsequence_id\tseq\ttype\n"
        "1.0\ta\tp1\tMAA\traw\n"
        "2.0\tb\t\t\t\n"
    )
    metadata = [
        {
            "genome_id": "G1",
            "domain": "bacteria",
            "reference_tsv": "G1_annotation.tsv",
            "output_name": "G1_seq.tsv",
        }
    ]

    summary = summarize_batch.summarize(metadata, reference_dir, results_dir)

    row = summary[0]
    assert row["status"] == "partial"
    assert row["matched_masses"] == 1
    assert row["unmatched_masses"] == 1
    assert row["raw"] == 1
    assert row["error"] == ""
