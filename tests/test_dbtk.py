import csv
import shutil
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


def copy_bin(tmp_path):
    target = tmp_path / "bin"
    shutil.copytree(BIN_DIR, target)
    return target


def read_mw_rows():
    with (BIN_DIR / "mw.txt").open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_load_dbtk_candidates_rejects_truncated_mw_s(tmp_path):
    bin_dir = copy_bin(tmp_path)
    mw_s = bin_dir / "mw_s.txt"
    lines = mw_s.read_text().splitlines()
    mw_s.write_text("\n".join(lines[:-1]) + "\n")

    with pytest.raises(ValueError, match="mass window"):
        dbtk_masses.load_dbtk_candidates(bin_dir)


def test_load_dbtk_candidates_rejects_out_of_window_mw_s_row(tmp_path):
    bin_dir = copy_bin(tmp_path)
    in_window = {
        line.split("\t")[0]
        for line in (bin_dir / "mw_s.txt").read_text().splitlines()
        if line
    }
    out_of_window = next(
        row for row in read_mw_rows() if row["#Gene Id"] not in in_window
    )
    with (bin_dir / "mw_s.txt").open("a") as handle:
        handle.write(f"{out_of_window['#Gene Id']}\t{out_of_window['average MH+']}\n")

    with pytest.raises(ValueError, match="mass window"):
        dbtk_masses.load_dbtk_candidates(bin_dir)


def test_load_dbtk_candidates_rejects_duplicate_mw_s_ids(tmp_path):
    bin_dir = copy_bin(tmp_path)
    mw_s = bin_dir / "mw_s.txt"
    lines = mw_s.read_text().splitlines()
    mw_s.write_text("\n".join(lines + [lines[0]]) + "\n")

    with pytest.raises(ValueError, match="duplicate protein ID in mw_s"):
        dbtk_masses.load_dbtk_candidates(bin_dir)


def test_load_dbtk_candidates_rejects_truncated_mw(tmp_path):
    bin_dir = copy_bin(tmp_path)
    missing_id = (bin_dir / "mw_s.txt").read_text().splitlines()[0].split("\t")[0]
    mw = bin_dir / "mw.txt"
    kept = [
        line
        for line in mw.read_text().splitlines()
        if not line.startswith(missing_id + "\t")
    ]
    mw.write_text("\n".join(kept) + "\n")

    with pytest.raises(ValueError, match="absent from mw.txt"):
        dbtk_masses.load_dbtk_candidates(bin_dir)


def test_load_dbtk_candidates_accepts_empty_mw_s(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "mw.txt").write_text(
        "#Gene Id\taverage MH+\tmonoisotopic MH+\tSequence\n"
        "p1\t1000.0\t999.0\tMAAA\n"
    )
    (bin_dir / "mw_s.txt").write_text("")

    assert dbtk_masses.load_dbtk_candidates(bin_dir) == []


def test_load_dbtk_candidates_accepts_long_sequences(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    sequence = "A" * 140_000
    (bin_dir / "mw.txt").write_text(
        "#Gene Id\taverage MH+\tmonoisotopic MH+\tSequence\n"
        f"p1\t1000.0\t999.0\t{sequence}\n"
    )
    (bin_dir / "mw_s.txt").write_text("")

    assert dbtk_masses.load_dbtk_candidates(bin_dir) == []
