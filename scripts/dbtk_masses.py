"""Load mass candidates from GPMsDB-dbtk's mw.txt and mw_s.txt."""

import csv
from pathlib import Path

from candidate import Candidate

MW_HEADER = ["#Gene Id", "average MH+", "monoisotopic MH+", "Sequence"]
MET_CLEAVAGE_RESIDUES = set("GASPVTC")
MASS_TOLERANCE = 1e-6
MASS_WINDOW = (2000.0, 15000.0)

# Some Prodigal ORFs are far longer than the csv module's default field limit.
csv.field_size_limit(10**9)


def _bin_dirs(path):
    path = Path(path)
    if (path / "mw_s.txt").is_file():
        return [path]
    bin_dirs = sorted(p.parent for p in path.glob("bins/*/mw_s.txt"))
    if not bin_dirs:
        raise FileNotFoundError(f"no mw_s.txt found under {path}")
    return bin_dirs


def _read_mw(mw_txt):
    with mw_txt.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if header != MW_HEADER:
            raise ValueError(f"unexpected mw.txt header: {header}")
        proteins = {}
        for row in reader:
            if not row:
                continue
            protein_id, average, _monoisotopic, sequence = row
            if protein_id in proteins:
                raise ValueError(f"duplicate protein ID in {mw_txt}: {protein_id}")
            proteins[protein_id] = (float(average), sequence)
    return proteins


def _read_mw_s(mw_s_txt):
    rows = []
    with mw_s_txt.open(newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row:
                continue
            protein_id, mass = row
            rows.append((protein_id, float(mass)))
    return rows


def _classify(sequence):
    if len(sequence) > 1 and sequence[0] == "M" and sequence[1] in MET_CLEAVAGE_RESIDUES:
        return "met-removed", sequence[1:]
    return "raw", sequence


def _load_bin(bin_dir):
    proteins = _read_mw(bin_dir / "mw.txt")
    expected = {
        protein_id
        for protein_id, (average, _) in proteins.items()
        if MASS_WINDOW[0] < average < MASS_WINDOW[1]
    }
    observed = set()
    candidates = []
    for protein_id, mass in _read_mw_s(bin_dir / "mw_s.txt"):
        if protein_id not in proteins:
            raise ValueError(f"protein ID absent from mw.txt: {protein_id}")
        if protein_id in observed:
            raise ValueError(f"duplicate protein ID in mw_s.txt: {protein_id}")
        observed.add(protein_id)
        average, sequence = proteins[protein_id]
        if abs(mass - average) > MASS_TOLERANCE:
            raise ValueError(
                f"mass mismatch for {protein_id}: mw_s={mass}, mw.txt={average}"
            )
        kind, processed_sequence = _classify(sequence)
        candidates.append(Candidate(mass, protein_id, processed_sequence, kind, "dbtk"))
    if observed != expected:
        raise ValueError(
            "mw_s.txt does not match the mass window: "
            f"missing {len(expected - observed)}, extra {len(observed - expected)}"
        )
    return candidates


def load_dbtk_candidates(path):
    candidates = []
    for bin_dir in _bin_dirs(path):
        candidates.extend(_load_bin(bin_dir))
    return candidates
