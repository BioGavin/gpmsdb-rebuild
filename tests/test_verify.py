from collections import Counter
from pathlib import Path

import pytest

import build_annotation
import verify_reproduction
from dbtk_masses import load_dbtk_candidates
from mass import load_mass_tables
from signalp_mature import combine_model_candidates

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
BIN_DIR = DATA / "demo" / "dbtk" / "bins" / "GCA_000006155.2_ASM615v2_genomic"
SIGNALP_DIR = DATA / "demo" / "signalp"
REFERENCE = DATA / "reference" / "GCA_000006155.2_annotation.tsv"
MASS_FIXTURE = ROOT / "tests" / "fixtures" / "amino_acid_masses.py"


@pytest.fixture(scope="module")
def rebuilt_rows():
    average, _ = load_mass_tables(MASS_FIXTURE)
    candidates = load_dbtk_candidates(BIN_DIR) + combine_model_candidates(
        [
            ("g+", SIGNALP_DIR / "g+_mature.fasta"),
            ("g-", SIGNALP_DIR / "g-_mature.fasta"),
        ],
        average,
    )
    return build_annotation.build_rows(
        build_annotation.read_reference(REFERENCE), candidates
    )


def test_check_accepts_the_reproduced_table(rebuilt_rows):
    reference = build_annotation.read_reference(REFERENCE)

    problems = verify_reproduction.check(
        rebuilt_rows,
        reference,
        Counter({"raw": 1221, "met-removed": 496, "mature": 138}),
    )

    assert problems == []


def test_check_reports_a_missing_reference_mass():
    rows = [
        {
            "mass_da": "1.0",
            "annotation": "",
            "sequence_id": "protein_1",
            "seq": "A",
            "type": "raw",
        }
    ]
    reference = [("1.0", ""), ("2.0", "")]

    problems = verify_reproduction.check(rows, reference)

    assert any("2.0" in problem for problem in problems)


def test_check_accepts_unmatched_blank_rows():
    rows = [
        {
            "mass_da": "1.0",
            "annotation": "anno",
            "sequence_id": "",
            "seq": "",
            "type": "",
        }
    ]

    assert verify_reproduction.check(rows, [("1.0", "anno")]) == []


def test_check_rejects_a_partially_filled_row():
    rows = [
        {
            "mass_da": "1.0",
            "annotation": "",
            "sequence_id": "",
            "seq": "MAA",
            "type": "",
        }
    ]

    problems = verify_reproduction.check(rows, [("1.0", "")])

    assert any("unknown type" in problem for problem in problems)
    assert any("missing sequence_id or seq" in problem for problem in problems)
