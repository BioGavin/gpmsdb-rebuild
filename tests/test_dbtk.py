import csv
from collections import Counter
from pathlib import Path

import pytest

import dbtk_masses

BIN_DIR = (
    Path(__file__).resolve().parents[1]
    / "data"
    / "demo"
    / "dbtk"
    / "bins"
    / "GCA_000006155.2_ASM615v2_genomic"
)


def read_mw_sequences():
    with (BIN_DIR / "mw.txt").open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return {row["#Gene Id"]: row["Sequence"] for row in reader}


def test_load_dbtk_candidates_reproduces_raw_and_met_removed_counts():
    candidates = dbtk_masses.load_dbtk_candidates(BIN_DIR)

    assert len(candidates) == 1717
    assert Counter(c.kind for c in candidates) == Counter(
        {"raw": 1221, "met-removed": 496}
    )


def test_met_removed_candidate_drops_the_leading_methionine():
    sequences = read_mw_sequences()
    candidates = dbtk_masses.load_dbtk_candidates(BIN_DIR)
    candidate = next(c for c in candidates if c.kind == "met-removed")

    original = sequences[candidate.sequence_id]
    assert original.startswith("M")
    assert candidate.sequence == original[1:]
    assert candidate.sequence[0] in "GASPVTC"


def test_raw_candidate_keeps_the_full_sequence():
    sequences = read_mw_sequences()
    candidates = dbtk_masses.load_dbtk_candidates(BIN_DIR)
    candidate = next(c for c in candidates if c.kind == "raw")

    assert candidate.sequence == sequences[candidate.sequence_id]
    starts_with_cleavable_met = (
        candidate.sequence.startswith("M")
        and len(candidate.sequence) > 1
        and candidate.sequence[1] in "GASPVTC"
    )
    assert not starts_with_cleavable_met


MASS_FIXTURE = (
    Path(__file__).resolve().parent / "fixtures" / "amino_acid_masses.py"
)


def write_edge_bin(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "genes.faa").write_text(
        ">edge_cleavable # 1 # 30 # 1 # ID=1_1;partial=10;start_type=Edge\n"
        "VALVTPIAMEK*\n"
        ">edge_raw # 1 # 30 # 1 # ID=2_1;partial=10;start_type=Edge\n"
        "VWLVTPIAMEK*\n"
        ">normal # 1 # 30 # 1 # ID=3_1;partial=00;start_type=ATG\n"
        "MALVTPIAMEK*\n"
        ">edge_nonstart # 1 # 30 # 1 # ID=4_1;partial=10;start_type=Edge\n"
        "AALVTPIAMEK*\n"
        ">edge_starts_with_met # 1 # 30 # 1 # ID=5_1;partial=10;start_type=Edge\n"
        "MALVTPIAMEK*\n"
    )
    (bin_dir / "genes.fna").write_text(
        ">edge_cleavable\nGTGGCGCTGGTCACCCCGATCGCGATGGAG\n"
        ">edge_raw\nGTGTGGCTGGTCACCCCGATCGCGATGGAG\n"
        ">normal\nATGGCGCTGGTCACCCCGATCGCGATGGAG\n"
        ">edge_nonstart\nGCTGCGCTGGTCACCCCGATCGCGATGGAG\n"
        ">edge_starts_with_met\nATGGCGCTGGTCACCCCGATCGCGATGGAG\n"
    )
    return bin_dir


def test_load_edge_candidates_rebuilds_start_translated_variants(tmp_path):
    from mass import load_mass_tables, mh_plus

    average, _ = load_mass_tables(MASS_FIXTURE)
    bin_dir = write_edge_bin(tmp_path)

    candidates = dbtk_masses.load_edge_candidates(bin_dir, average)

    by_id = {c.sequence_id: c for c in candidates}
    assert set(by_id) == {"edge_cleavable", "edge_raw"}

    cleavable = by_id["edge_cleavable"]
    assert (cleavable.sequence, cleavable.kind) == ("ALVTPIAMEK*", "met-removed")
    assert cleavable.mass == pytest.approx(mh_plus("ALVTPIAMEK*", average))

    raw = by_id["edge_raw"]
    assert (raw.sequence, raw.kind) == ("MWLVTPIAMEK*", "raw")
    assert raw.mass == pytest.approx(mh_plus("MWLVTPIAMEK*", average))


def test_load_edge_candidates_returns_nothing_without_nucleotides(tmp_path):
    from mass import load_mass_tables

    average, _ = load_mass_tables(MASS_FIXTURE)
    bin_dir = write_edge_bin(tmp_path)
    (bin_dir / "genes.fna").unlink()

    assert dbtk_masses.load_edge_candidates(bin_dir, average) == []
