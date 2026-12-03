from pathlib import Path

import pytest

import mass

FIXTURE = Path(__file__).parent / "fixtures" / "amino_acid_masses.py"


def test_load_mass_tables_reads_nested_assignments():
    average, monoisotopic = mass.load_mass_tables(FIXTURE)

    assert average["A"] == 71.0788
    assert monoisotopic["A"] == 71.03711
    assert average["O"] == 237.3018
    assert len(average) == 22
    assert len(monoisotopic) == 22


def test_mh_plus_includes_terminal_groups_and_residues():
    average, _ = mass.load_mass_tables(FIXTURE)

    assert mass.mh_plus("MA", average) == pytest.approx(221.28924)


def test_mh_plus_ignores_unlisted_symbols():
    average, _ = mass.load_mass_tables(FIXTURE)

    assert mass.mh_plus("A*", average) == pytest.approx(90.09664)
