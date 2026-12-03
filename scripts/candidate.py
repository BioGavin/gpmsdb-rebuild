from typing import NamedTuple


class Candidate(NamedTuple):
    mass: float
    sequence_id: str
    sequence: str
    kind: str
    source: str
