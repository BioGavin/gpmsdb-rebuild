import csv
from collections import Counter
from pathlib import Path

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
