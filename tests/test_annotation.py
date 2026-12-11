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


def candidate(mass, sequence_id, sequence, kind="raw", source="dbtk"):
    from candidate import Candidate

    return Candidate(mass, sequence_id, sequence, kind, source)


def test_build_rows_collapses_duplicate_candidates_with_the_same_sequence():
    rows = build_annotation.build_rows(
        [("1000.5", "anno")],
        [
            candidate(1000.5, "b", "MAAA"),
            candidate(1000.5, "a", "MAAA"),
        ],
    )

    assert len(rows) == 1
    assert rows[0]["sequence_id"] == "a"
    assert rows[0]["seq"] == "MAAA"


def test_build_rows_breaks_same_mass_ties_deterministically():
    rows = build_annotation.build_rows(
        [("1000.5", "")],
        [
            candidate(1000.5, "b", "MAAI"),
            candidate(1000.5, "a", "MAAL"),
        ],
    )

    assert len(rows) == 1
    assert rows[0]["sequence_id"] == "a"
    assert rows[0]["seq"] == "MAAL"


def test_build_rows_prefers_primary_candidates_over_fallbacks():
    rows = build_annotation.build_rows(
        [("1000.5", "")],
        [candidate(1000.5, "primary", "MAAA")],
        fallbacks=[candidate(1000.5, "fallback", "MBBB")],
    )

    assert rows[0]["sequence_id"] == "primary"


def test_build_rows_uses_fallbacks_when_no_primary_candidate_matches():
    rows = build_annotation.build_rows(
        [("1000.5", "")],
        [],
        fallbacks=[candidate(1000.5, "fallback", "MBBB")],
    )

    assert rows[0]["sequence_id"] == "fallback"
    assert rows[0]["seq"] == "MBBB"


def test_build_rows_leaves_unmatched_masses_blank():
    rows = build_annotation.build_rows([("1000.5", "anno")], [])

    assert rows == [
        {
            "mass_da": "1000.5",
            "annotation": "anno",
            "sequence_id": "",
            "seq": "",
            "type": "",
        }
    ]


def test_build_rows_blanks_only_the_unmatched_rows():
    rows = build_annotation.build_rows(
        [("1000.5", "a"), ("2000.5", "b"), ("3000.5", "c")],
        [candidate(1000.5, "first", "MAAA"), candidate(3000.5, "third", "MCCC")],
    )

    assert [row["sequence_id"] for row in rows] == ["first", "", "third"]
    assert rows[1]["annotation"] == "b"
    assert rows[1]["seq"] == ""
    assert rows[1]["type"] == ""
