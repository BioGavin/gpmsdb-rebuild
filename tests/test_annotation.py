from collections import Counter
from pathlib import Path

import pytest

import build_annotation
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
def candidates():
    average, _ = load_mass_tables(MASS_FIXTURE)
    mature = combine_model_candidates(
        [
            ("g+", SIGNALP_DIR / "g+_mature.fasta"),
            ("g-", SIGNALP_DIR / "g-_mature.fasta"),
        ],
        average,
    )
    return load_dbtk_candidates(BIN_DIR) + mature


def test_build_rows_reproduces_every_reference_mass(candidates):
    rows = build_annotation.build_rows(
        build_annotation.read_reference(REFERENCE), candidates
    )

    assert len(rows) == 1855
    assert len({row["mass_da"] for row in rows}) == 1855
    assert Counter(row["type"] for row in rows) == Counter(
        {"raw": 1221, "met-removed": 496, "mature": 138}
    )
    assert all(row["sequence_id"] and row["seq"] for row in rows)


def test_build_rows_preserves_the_reference_mass_and_annotation(candidates):
    reference = build_annotation.read_reference(REFERENCE)
    rows = build_annotation.build_rows(reference, candidates)

    assert rows[0]["mass_da"] == reference[0][0]
    assert rows[0]["annotation"] == reference[0][1]
    assert any(row["annotation"] for row in rows)
