"""Amino-acid mass tables and MH+ calculation compatible with GPMsDB-dbtk 1.0.1."""

import ast
from pathlib import Path

TERMINAL_MASS = 18.01056 + 1.00728


def load_mass_tables(mw_py):
    source = Path(mw_py).read_text()
    tables = {}
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and target.id in {"aawa", "aawm"}:
                    tables[target.id] = ast.literal_eval(node.value)
    missing = {"aawa", "aawm"} - tables.keys()
    if missing:
        raise ValueError(f"missing mass tables in {mw_py}: {', '.join(sorted(missing))}")
    return tables["aawa"], tables["aawm"]


def mh_plus(sequence, residue_masses):
    mass = TERMINAL_MASS
    for residue in sequence:
        mass += residue_masses.get(residue, 0.0)
    return mass
