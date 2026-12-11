import shutil
from pathlib import Path

import resume

DATA = Path(__file__).resolve().parents[1] / "data"
DEMO_BIN = DATA / "demo" / "dbtk" / "bins" / "GCA_000006155.2_ASM615v2_genomic"
PEAK_HEADER = (
    "Genome Id\t# ribosomal peaks\t# other peaks\tribosomal list\t"
    "others list\tname\ttaxonomy"
)


def copy_demo_bin(tmp_path):
    target = tmp_path / "bins" / DEMO_BIN.name
    target.parent.mkdir()
    shutil.copytree(DEMO_BIN, target)
    return target


def write_signalp(out_dir, prefix, marker=True, summary="x\n", mature=">s\nM\n"):
    out_dir.mkdir(parents=True, exist_ok=True)
    if marker:
        (out_dir / f"{prefix}.done").write_text("ok\n")
    if summary is not None:
        (out_dir / f"{prefix}_summary.signalp5").write_text(summary)
    if mature is not None:
        (out_dir / f"{prefix}_mature.fasta").write_text(mature)


def write_reference(path):
    path.write_text("1000.5\tanno\n2000.5\t\n")
    return path


def write_rebuilt(path, rows):
    header = "mass_da\tannotation\tsequence_id\tseq\ttype\n"
    body = "".join("\t".join(row) + "\n" for row in rows)
    path.write_text(header + body)


def test_dbtk_bin_complete_accepts_valid_demo_bin():
    assert resume.dbtk_bin_complete(DEMO_BIN)


def test_dbtk_bin_complete_rejects_missing_mw_s(tmp_path):
    bin_dir = copy_demo_bin(tmp_path)
    (bin_dir / "mw_s.txt").unlink()

    assert not resume.dbtk_bin_complete(bin_dir)


def test_dbtk_bin_complete_rejects_mass_mismatch(tmp_path):
    bin_dir = copy_demo_bin(tmp_path)
    mw_s = bin_dir / "mw_s.txt"
    lines = mw_s.read_text().splitlines()
    protein_id, _ = lines[0].split("\t")
    lines[0] = f"{protein_id}\t123.0"
    mw_s.write_text("\n".join(lines) + "\n")

    assert not resume.dbtk_bin_complete(bin_dir)


def test_dbtk_bin_complete_rejects_missing_genes(tmp_path):
    bin_dir = copy_demo_bin(tmp_path)
    (bin_dir / "genes.faa").unlink()

    assert not resume.dbtk_bin_complete(bin_dir)


def make_genomes(tmp_path):
    genome_dir = tmp_path / "genomes"
    genome_dir.mkdir()
    (genome_dir / "G1.fna").write_text(">s\nACGT\n")
    (genome_dir / "G2.fna").write_text(">s\nACGT\n")
    return genome_dir


def test_pending_dbtk_returns_only_incomplete_genomes(tmp_path):
    genome_dir = make_genomes(tmp_path)
    bins = tmp_path / "dbtk" / "bins"
    bins.mkdir(parents=True)
    shutil.copytree(DEMO_BIN, bins / "G1")

    assert resume.pending_dbtk(genome_dir, tmp_path / "dbtk") == [
        genome_dir / "G2.fna"
    ]


def test_pending_dbtk_force_returns_all_genomes(tmp_path):
    genome_dir = make_genomes(tmp_path)
    bins = tmp_path / "dbtk" / "bins"
    bins.mkdir(parents=True)
    shutil.copytree(DEMO_BIN, bins / "G1")

    assert resume.pending_dbtk(genome_dir, tmp_path / "dbtk", force=True) == [
        genome_dir / "G1.fna",
        genome_dir / "G2.fna",
    ]


def test_signalp_model_complete_requires_marker_and_outputs(tmp_path):
    out = tmp_path / "signalp"
    write_signalp(out, "g+")

    assert resume.signalp_model_complete(out, "g+")


def test_signalp_model_complete_rejects_missing_marker(tmp_path):
    out = tmp_path / "signalp"
    write_signalp(out, "g+", marker=False)

    assert not resume.signalp_model_complete(out, "g+")


def test_signalp_model_complete_accepts_empty_mature_fasta_with_marker(tmp_path):
    out = tmp_path / "signalp"
    write_signalp(out, "g+", mature="")

    assert resume.signalp_model_complete(out, "g+")


def test_signalp_model_complete_rejects_missing_mature_fasta(tmp_path):
    out = tmp_path / "signalp"
    write_signalp(out, "g+", mature=None)

    assert not resume.signalp_model_complete(out, "g+")


def test_annotation_complete_accepts_verified_output(tmp_path):
    reference = write_reference(tmp_path / "ref.tsv")
    out = tmp_path / "out.tsv"
    write_rebuilt(
        out,
        [
            ("1000.5", "anno", "p1", "MAAA", "raw"),
            ("2000.5", "", "p2", "MBBB", "raw"),
        ],
    )

    assert resume.annotation_complete(out, reference)


def test_annotation_complete_rejects_truncated_output(tmp_path):
    reference = write_reference(tmp_path / "ref.tsv")
    out = tmp_path / "out.tsv"
    write_rebuilt(out, [("1000.5", "anno", "p1", "MAAA", "raw")])

    assert not resume.annotation_complete(out, reference)


def test_annotation_complete_rejects_missing_output(tmp_path):
    reference = write_reference(tmp_path / "ref.tsv")

    assert not resume.annotation_complete(tmp_path / "missing.tsv", reference)


def test_merge_peak_list_keeps_old_genomes_and_replaces_duplicates(tmp_path):
    old = tmp_path / "old.tsv"
    new = tmp_path / "new.tsv"
    out = tmp_path / "out.tsv"
    old.write_text(PEAK_HEADER + "\nA\t1\t0\t\t\t\t\nB\t1\t0\t\t\t\t\n")
    new.write_text(PEAK_HEADER + "\nB\t2\t0\t\t\t\t\nC\t3\t0\t\t\t\t\n")

    resume.merge_peak_list(old, new, out)

    lines = out.read_text().splitlines()
    assert lines[0] == PEAK_HEADER
    assert [line.split("\t")[0] for line in lines[1:]] == ["A", "B", "C"]
    assert lines[2].split("\t")[1] == "2"


def test_merge_peak_list_handles_missing_new_file(tmp_path):
    old = tmp_path / "old.tsv"
    out = tmp_path / "out.tsv"
    old.write_text(PEAK_HEADER + "\nA\t1\t0\t\t\t\t\n")

    resume.merge_peak_list(old, tmp_path / "missing.tsv", out)

    assert out.read_text() == old.read_text()


def test_dbtk_bin_complete_writes_marker_when_requested(tmp_path):
    bin_dir = copy_demo_bin(tmp_path)

    assert resume.dbtk_bin_complete(bin_dir, mark=True)
    assert (bin_dir / resume.DBTK_MARKER).is_file()


def test_dbtk_bin_complete_trusts_marker_without_revalidation(tmp_path):
    bin_dir = copy_demo_bin(tmp_path)
    assert resume.dbtk_bin_complete(bin_dir, mark=True)

    (bin_dir / "mw.txt").write_text("garbage\n")

    assert resume.dbtk_bin_complete(bin_dir)


def test_dbtk_bin_complete_drops_marker_when_output_missing(tmp_path):
    bin_dir = copy_demo_bin(tmp_path)
    assert resume.dbtk_bin_complete(bin_dir, mark=True)
    (bin_dir / "mw_s.txt").unlink()

    assert not resume.dbtk_bin_complete(bin_dir)
    assert not (bin_dir / resume.DBTK_MARKER).exists()


def test_pending_dbtk_marks_complete_bins(tmp_path):
    genome_dir = make_genomes(tmp_path)
    bins = tmp_path / "dbtk" / "bins"
    bins.mkdir(parents=True)
    shutil.copytree(DEMO_BIN, bins / "G1")

    assert resume.pending_dbtk(genome_dir, tmp_path / "dbtk") == [
        genome_dir / "G2.fna"
    ]
    assert (bins / "G1" / resume.DBTK_MARKER).is_file()


def test_pending_dbtk_force_clears_markers(tmp_path):
    genome_dir = make_genomes(tmp_path)
    bins = tmp_path / "dbtk" / "bins"
    bins.mkdir(parents=True)
    shutil.copytree(DEMO_BIN, bins / "G1")
    resume.pending_dbtk(genome_dir, tmp_path / "dbtk")

    assert resume.pending_dbtk(genome_dir, tmp_path / "dbtk", force=True) == [
        genome_dir / "G1.fna",
        genome_dir / "G2.fna",
    ]
    assert not (bins / "G1" / resume.DBTK_MARKER).exists()
