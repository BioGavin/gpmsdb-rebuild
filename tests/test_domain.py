from pathlib import Path

import build_annotation

DATA = Path(__file__).resolve().parents[1] / "data" / "demo" / "signalp"


def test_discover_mature_fastas_uses_both_models_for_bacteria():
    fastas = build_annotation.discover_mature_fastas(DATA, "bacteria")

    assert [model for model, _ in fastas] == ["g+", "g-"]


def test_discover_mature_fastas_uses_arch_for_archaea():
    fastas = build_annotation.discover_mature_fastas(DATA, "archaea")

    assert fastas == [("arch", DATA / "arch_mature.fasta")]
