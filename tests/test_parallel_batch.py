import threading

import pytest

import parallel_batch


def make_workspace(tmp_path, genome_ids=("G1",)):
    dbtk_dir = tmp_path / "dbtk"
    reference_dir = tmp_path / "reference"
    reference_dir.mkdir()
    for genome_id in genome_ids:
        bin_dir = dbtk_dir / "bins" / genome_id
        bin_dir.mkdir(parents=True)
        (bin_dir / "genes.faa").write_text(">p1\nMAAA\n")
        (reference_dir / f"{genome_id}.tsv").write_text("1000.5\tanno\n")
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


def write_signalp_stub(script_dir, failing_id=None):
    script_dir.mkdir(parents=True, exist_ok=True)
    path = script_dir / "02_signalp.sh"
    body = (
        "#!/usr/bin/env bash\n"
        'printf "%s\\t%s\\n" "02_signalp.sh" "$*" >> "$STUB_CALLS"\n'
    )
    if failing_id is not None:
        body += f'[ "$4" = "{failing_id}" ] && exit 1\n'
    body += "exit 0\n"
    path.write_text(body)
    path.chmod(0o755)
    return path


def row_for(genome_id):
    return {
        "genome_id": genome_id,
        "domain": "bacteria",
        "reference_tsv": f"{genome_id}.tsv",
        "output_name": f"{genome_id}_seq.tsv",
    }


def run_main(tmp_path, script_dir, rows, monkeypatch):
    monkeypatch.setenv("STUB_CALLS", str(tmp_path / "calls.txt"))
    rows_file = tmp_path / "rows.tsv"
    rows_file.write_text(
        "".join(
            f"{row['genome_id']}\t{row['domain']}\t{row['reference_tsv']}\t"
            f"{row['output_name']}\n"
            for row in rows
        )
    )
    results_dir = tmp_path / "results"
    status = parallel_batch.main(
        [
            "--rows",
            str(rows_file),
            "--dbtk-dir",
            str(tmp_path / "dbtk"),
            "--reference-dir",
            str(tmp_path / "reference"),
            "--results-dir",
            str(results_dir),
            "--script-dir",
            str(script_dir),
        ]
    )
    return status, results_dir


def test_run_signalp_runs_the_signalp_script(tmp_path, monkeypatch):
    dbtk_dir, _ = make_workspace(tmp_path)
    script_dir = tmp_path / "scripts"
    write_stub(script_dir, "02_signalp.sh")
    calls = tmp_path / "calls.txt"
    monkeypatch.setenv("STUB_CALLS", str(calls))

    ok, message = parallel_batch.run_signalp(
        row_for("G1"),
        dbtk_dir=dbtk_dir,
        results_dir=tmp_path / "results",
        script_dir=script_dir,
    )

    assert ok, message
    steps = [line.split("\t")[0] for line in calls.read_text().splitlines()]
    assert steps == ["02_signalp.sh"]
    logs = tmp_path / "results" / "G1" / "logs"
    assert (logs / "02_signalp.log").is_file()


def test_run_signalp_reports_missing_dbtk_output(tmp_path, monkeypatch):
    dbtk_dir, _ = make_workspace(tmp_path)
    script_dir = tmp_path / "scripts"
    write_stub(script_dir, "02_signalp.sh")
    calls = tmp_path / "calls.txt"
    monkeypatch.setenv("STUB_CALLS", str(calls))
    (dbtk_dir / "bins" / "G1" / "genes.faa").unlink()

    ok, message = parallel_batch.run_signalp(
        row_for("G1"),
        dbtk_dir=dbtk_dir,
        results_dir=tmp_path / "results",
        script_dir=script_dir,
    )

    assert not ok
    assert message == "dbtk output missing"
    assert not calls.exists()


def test_run_annotation_runs_the_annotation_script(tmp_path, monkeypatch):
    dbtk_dir, reference_dir = make_workspace(tmp_path)
    script_dir = tmp_path / "scripts"
    write_stub(script_dir, "03_annotation.sh")
    calls = tmp_path / "calls.txt"
    monkeypatch.setenv("STUB_CALLS", str(calls))

    ok, message = parallel_batch.run_annotation(
        row_for("G1"),
        dbtk_dir=dbtk_dir,
        reference_dir=reference_dir,
        results_dir=tmp_path / "results",
        script_dir=script_dir,
    )

    assert ok, message
    steps = [line.split("\t")[0] for line in calls.read_text().splitlines()]
    assert steps == ["03_annotation.sh"]
    logs = tmp_path / "results" / "G1" / "logs"
    assert (logs / "03_annotation.log").is_file()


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
    errors = parallel_batch.run_pool(rows, 3, work, label="test")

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


def test_main_runs_both_stages_and_keeps_the_exit_code_clean(
    tmp_path, monkeypatch, capsys
):
    make_workspace(tmp_path)
    script_dir = tmp_path / "scripts"
    write_stub(script_dir, "02_signalp.sh")
    write_stub(script_dir, "03_annotation.sh")

    status, results_dir = run_main(tmp_path, script_dir, [row_for("G1")], monkeypatch)

    assert status == 0
    assert not (results_dir / "failed_genomes.txt").exists()
    steps = [
        line.split("\t")[0]
        for line in (tmp_path / "calls.txt").read_text().splitlines()
    ]
    assert steps == ["02_signalp.sh", "03_annotation.sh"]
    output = capsys.readouterr().out
    assert "[signalp] 1 genomes (1 bacteria, 0 archaea), 1 workers" in output
    assert "[annotation] 1 genomes, 1 workers" in output


def test_main_records_signalp_failures(tmp_path, monkeypatch):
    make_workspace(tmp_path)
    script_dir = tmp_path / "scripts"
    write_stub(script_dir, "02_signalp.sh", exit_code=1)
    write_stub(script_dir, "03_annotation.sh")

    status, results_dir = run_main(tmp_path, script_dir, [row_for("G1")], monkeypatch)

    assert status == 1
    failures = (results_dir / "failed_genomes.txt").read_text().splitlines()
    assert failures == [
        "G1\t02_signalp.sh failed; see "
        + str(results_dir / "G1" / "logs" / "02_signalp.log")
    ]
    steps = [
        line.split("\t")[0]
        for line in (tmp_path / "calls.txt").read_text().splitlines()
    ]
    assert steps == ["02_signalp.sh"]


def test_main_skips_annotation_for_genomes_that_fail_signalp(
    tmp_path, monkeypatch, capsys
):
    make_workspace(tmp_path, ["G1", "G2"])
    script_dir = tmp_path / "scripts"
    write_signalp_stub(script_dir, failing_id="G2")
    write_stub(script_dir, "03_annotation.sh")

    status, results_dir = run_main(
        tmp_path, script_dir, [row_for("G1"), row_for("G2")], monkeypatch
    )

    assert status == 1
    calls = (tmp_path / "calls.txt").read_text().splitlines()
    annotation_calls = [line for line in calls if line.startswith("03_annotation.sh")]
    assert len(annotation_calls) == 1
    assert "bins/G1" in annotation_calls[0]
    failures = (results_dir / "failed_genomes.txt").read_text().splitlines()
    assert failures == [
        "G2\t02_signalp.sh failed; see "
        + str(results_dir / "G2" / "logs" / "02_signalp.log")
    ]
    output = capsys.readouterr().out
    assert "[annotation] 1 genomes (1 skipped), 1 workers" in output


def test_main_records_annotation_failures(tmp_path, monkeypatch):
    make_workspace(tmp_path, ["G1", "G2"])
    script_dir = tmp_path / "scripts"
    write_stub(script_dir, "02_signalp.sh")
    write_stub(script_dir, "03_annotation.sh", exit_code=1)

    status, results_dir = run_main(
        tmp_path, script_dir, [row_for("G1"), row_for("G2")], monkeypatch
    )

    assert status == 1
    failures = (results_dir / "failed_genomes.txt").read_text().splitlines()
    assert len(failures) == 2
    assert failures[0].startswith("G1\t03_annotation.sh failed")
