import csv
from pathlib import Path

import pytest

import signalp_mature
from mass import load_mass_tables

DATA = Path(__file__).resolve().parents[1] / "data" / "demo" / "signalp"
FIXTURE = Path(__file__).parent / "fixtures" / "amino_acid_masses.py"

MASS_MIN = 2000
MASS_MAX = 15000


@pytest.fixture(scope="module")
def average_masses():
    average, _ = load_mass_tables(FIXTURE)
    return average


def test_g_plus_mature_candidates_match_the_window_count(average_masses):
    candidates = signalp_mature.load_mature_candidates(
        DATA / "g+_mature.fasta", average_masses, "g+"
    )

    assert len(candidates) == 115


def test_g_minus_mature_candidates_match_the_window_count(average_masses):
    candidates = signalp_mature.load_mature_candidates(
        DATA / "g-_mature.fasta", average_masses, "g-"
    )

    assert len(candidates) == 104


def test_combined_models_dedup_shared_mature_sequences(average_masses):
    plus = signalp_mature.load_mature_candidates(
        DATA / "g+_mature.fasta", average_masses, "g+"
    )
    minus = signalp_mature.load_mature_candidates(
        DATA / "g-_mature.fasta", average_masses, "g-"
    )

    combined = signalp_mature.combine_model_candidates(
        [("g+", DATA / "g+_mature.fasta"), ("g-", DATA / "g-_mature.fasta")],
        average_masses,
    )

    plus_keys = {(c.sequence_id, c.sequence) for c in plus}
    minus_keys = {(c.sequence_id, c.sequence) for c in minus}
    assert len(plus_keys & minus_keys) == 81
    assert len(combined) == 138


def test_masses_match_the_reference_mature_mass_table(average_masses):
    candidates = signalp_mature.load_mature_candidates(
        DATA / "g+_mature.fasta", average_masses, "g+"
    )
    with (DATA / "g+_mature_masses.tsv").open(newline="") as handle:
        reference = {
            round(float(row["average MH+"]), 6)
            for row in csv.DictReader(handle, delimiter="\t")
            if MASS_MIN < float(row["average MH+"]) < MASS_MAX
        }

    assert {round(c.mass, 6) for c in candidates} == reference
