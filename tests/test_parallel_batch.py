import threading
from pathlib import Path

import pytest

import parallel_batch


def make_workspace(tmp_path):
    dbtk_dir = tmp_path / "dbtk"
    bin_dir = dbtk_dir / "bins" / "G1"
    bin_dir.mkdir(parents=True)
    (bin_dir / "genes.faa").write_text(">p1\nMAAA\n")
    reference_dir = tmp_path / "reference"
    reference_dir.mkdir()
    (reference_dir / "G1.tsv").write_text("1000.5\tanno\n")
    return dbtk_dir, reference_dir


def write_stub(script_dir, name, exit_code=0):
    script_dir.mkdir(parents=True, exist_ok=True)
    path = script_dir / name
    path.write_text(
        "#!/usr/bin/env bash\n"
        f'printf "%s\\t%s\\n" "{name}" "$*" >> "$STUB_CALLS"\n'
        f"exit {exit_code}\n"
    )
    path.chmod(0o755)
    return path


def row_for(genome_id, output_name="G1_seq.tsv"):
    return {
        "genome_id": genome_id,
        "domain": "bacteria",
        "reference_tsv": f"{genome_id}.tsv",
        "output_name": output_name,
    }


def test_run_one_runs_signalp_then_annotation(tmp_path, monkeypatch):
    dbtk_dir, reference_dir = make_workspace(tmp_path)
    script_dir = tmp_path / "scripts"
    write_stub(script_dir, "02_signalp.sh")
    write_stub(script_dir, "03_annotation.sh")
    calls = tmp_path / "calls.txt"
    monkeypatch.setenv("STUB_CALLS", str(calls))

    ok, message = parallel_batch.run_one(
        row_for("G1"),
        dbtk_dir=dbtk_dir,
        reference_dir=reference_dir,
        results_dir=tmp_path / "results",
        script_dir=script_dir,
    )

    assert ok, message
    steps = [line.split("\t")[0] for line in calls.read_text().splitlines()]
    assert steps == ["02_signalp.sh", "03_annotation.sh"]
    logs = tmp_path / "results" / "G1" / "logs"
    assert (logs / "02_signalp.log").is_file()
    assert (logs / "03_annotation.log").is_file()


def test_run_one_reports_missing_dbtk_output(tmp_path, monkeypatch):
    dbtk_dir, reference_dir = make_workspace(tmp_path)
    script_dir = tmp_path / "scripts"
    write_stub(script_dir, "02_signalp.sh")
    write_stub(script_dir, "03_annotation.sh")
    calls = tmp_path / "calls.txt"
    monkeypatch.setenv("STUB_CALLS", str(calls))
    (dbtk_dir / "bins" / "G1" / "genes.faa").unlink()

    ok, message = parallel_batch.run_one(
        row_for("G1"),
        dbtk_dir=dbtk_dir,
        reference_dir=reference_dir,
        results_dir=tmp_path / "results",
        script_dir=script_dir,
    )

    assert not ok
    assert message == "dbtk output missing"
    assert not calls.exists()


def test_run_one_stops_when_signalp_fails(tmp_path, monkeypatch):
    dbtk_dir, reference_dir = make_workspace(tmp_path)
    script_dir = tmp_path / "scripts"
    write_stub(script_dir, "02_signalp.sh", exit_code=1)
    write_stub(script_dir, "03_annotation.sh")
    calls = tmp_path / "calls.txt"
    monkeypatch.setenv("STUB_CALLS", str(calls))

    ok, message = parallel_batch.run_one(
        row_for("G1"),
        dbtk_dir=dbtk_dir,
        reference_dir=reference_dir,
        results_dir=tmp_path / "results",
        script_dir=script_dir,
    )

    assert not ok
    assert "02_signalp.sh failed" in message
    steps = [line.split("\t")[0] for line in calls.read_text().splitlines()]
    assert steps == ["02_signalp.sh"]


def test_run_pool_processes_every_row_once_and_collects_failures():
    seen = []
    lock = threading.Lock()

    def work(row):
        with lock:
            seen.append(row["genome_id"])
        if row["genome_id"] == "G3":
            return False, "boom"
        return True, "ok"

    rows = [{"genome_id": f"G{i}"} for i in range(6)]
    errors = parallel_batch.run_pool(rows, 3, work)

    assert sorted(seen) == [f"G{i}" for i in range(6)]
    assert errors == [("G3", "boom")]


def test_write_failures_writes_the_list_and_clears_it(tmp_path):
    path = tmp_path / "failed_genomes.txt"

    parallel_batch.write_failures(path, [("G1", "boom"), ("G2", "bang")])
    assert path.read_text().splitlines() == ["G1\tboom", "G2\tbang"]

    parallel_batch.write_failures(path, [])
    assert not path.exists()


def test_resolve_jobs_defaults_to_one(monkeypatch):
    monkeypatch.delenv("SIGNALP_JOBS", raising=False)
    assert parallel_batch.resolve_jobs(None) == 1


def test_resolve_jobs_reads_the_environment(monkeypatch):
    monkeypatch.setenv("SIGNALP_JOBS", "4")
    assert parallel_batch.resolve_jobs(None) == 4


def test_resolve_jobs_rejects_a_non_positive_value():
    with pytest.raises(ValueError, match="SIGNALP_JOBS"):
        parallel_batch.resolve_jobs("0")


def test_read_rows_parses_headerless_batch_rows(tmp_path):
    rows_file = tmp_path / "rows.tsv"
    rows_file.write_text(
        "G1\tbacteria\tG1.tsv\tG1_seq.tsv\n"
        "\n"
        "G2\tarchaea\tG2.tsv\tG2_seq.tsv\n"
    )

    rows = parallel_batch.read_rows(rows_file)

    assert [row["genome_id"] for row in rows] == ["G1", "G2"]
    assert rows[1]["domain"] == "archaea"
    assert rows[1]["output_name"] == "G2_seq.tsv"


def test_read_rows_rejects_a_malformed_row(tmp_path):
    rows_file = tmp_path / "rows.tsv"
    rows_file.write_text("G1\tbacteria\n")

    with pytest.raises(ValueError, match="4 columns"):
        parallel_batch.read_rows(rows_file)


def test_main_runs_rows_and_keeps_the_exit_code_clean(tmp_path, monkeypatch):
    dbtk_dir, reference_dir = make_workspace(tmp_path)
    script_dir = tmp_path / "scripts"
    write_stub(script_dir, "02_signalp.sh")
    write_stub(script_dir, "03_annotation.sh")
    monkeypatch.setenv("STUB_CALLS", str(tmp_path / "calls.txt"))
    rows_file = tmp_path / "rows.tsv"
    rows_file.write_text("G1\tbacteria\tG1.tsv\tG1_seq.tsv\n")
    results_dir = tmp_path / "results"

    status = parallel_batch.main(
        [
            "--rows",
            str(rows_file),
            "--dbtk-dir",
            str(dbtk_dir),
            "--reference-dir",
            str(reference_dir),
            "--results-dir",
            str(results_dir),
            "--script-dir",
            str(script_dir),
        ]
    )

    assert status == 0
    assert not (results_dir / "failed_genomes.txt").exists()


def test_main_records_failures(tmp_path, monkeypatch):
    dbtk_dir, reference_dir = make_workspace(tmp_path)
    script_dir = tmp_path / "scripts"
    write_stub(script_dir, "02_signalp.sh", exit_code=1)
    write_stub(script_dir, "03_annotation.sh")
    monkeypatch.setenv("STUB_CALLS", str(tmp_path / "calls.txt"))
    rows_file = tmp_path / "rows.tsv"
    rows_file.write_text("G1\tbacteria\tG1.tsv\tG1_seq.tsv\n")
    results_dir = tmp_path / "results"

    status = parallel_batch.main(
        [
            "--rows",
            str(rows_file),
            "--dbtk-dir",
            str(dbtk_dir),
            "--reference-dir",
            str(reference_dir),
            "--results-dir",
            str(results_dir),
            "--script-dir",
            str(script_dir),
        ]
    )

    assert status == 1
    failures = (results_dir / "failed_genomes.txt").read_text().splitlines()
    assert failures == [
        "G1\t02_signalp.sh failed; see "
        + str(results_dir / "G1" / "logs" / "02_signalp.log")
    ]
