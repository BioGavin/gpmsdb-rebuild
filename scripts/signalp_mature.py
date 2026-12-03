"""Load mature-peptide candidates from SignalP 5.0 -mature FASTA files."""

from pathlib import Path

from candidate import Candidate
from mass import mh_plus

MASS_MIN = 2000
MASS_MAX = 15000


def read_fasta(path):
    records = []
    with Path(path).open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                fields = line[1:].split()
                if not fields:
                    raise ValueError(f"FASTA header has no protein ID: {path}")
                records.append([fields[0], []])
            elif records:
                records[-1][1].append(line)
            else:
                raise ValueError(f"sequence before its header: {path}")
    if not records or any(not parts for _, parts in records):
        raise ValueError(f"FASTA must contain nonempty sequences: {path}")
    return [(protein_id, "".join(parts)) for protein_id, parts in records]


def load_mature_candidates(mature_fasta, residue_masses, source):
    candidates = []
    for protein_id, sequence in read_fasta(mature_fasta):
        mass = mh_plus(sequence, residue_masses)
        if MASS_MIN < mass < MASS_MAX:
            candidates.append(Candidate(mass, protein_id, sequence, "mature", source))
    return candidates


def combine_model_candidates(model_fastas, residue_masses):
    seen = set()
    combined = []
    for source, path in model_fastas:
        for candidate in load_mature_candidates(path, residue_masses, source):
            key = (candidate.sequence_id, candidate.sequence)
            if key in seen:
                continue
            seen.add(key)
            combined.append(candidate)
    return sorted(combined, key=lambda c: (c.mass, c.sequence_id, c.sequence))
