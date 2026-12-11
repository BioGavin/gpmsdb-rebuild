import io
import os
import subprocess
import sys

import dbtk_progress
import progress_bar


def make_bins(tmp_path, done_ids):
    bins = tmp_path / "bins"
    for genome_id in done_ids:
        bin_dir = bins / genome_id
        bin_dir.mkdir(parents=True)
        (bin_dir / "mw_s.txt").write_text("p1\t2500.0\n")
    return bins


def write_rows(tmp_path, genome_ids):
    rows = tmp_path / "rows.tsv"
    rows.write_text(
        "".join(
            f"{genome_id}\tbacteria\t{genome_id}_annotation.tsv\t{genome_id}_seq.tsv\n"
            for genome_id in genome_ids
        )
    )
    return rows


def quiet_bar(total):
    return progress_bar.ProgressBar(
        "dbtk", total, stream=io.StringIO(), enabled=False
    )


def test_read_genome_ids_takes_the_first_column(tmp_path):
    rows = write_rows(tmp_path, ["G1", "G2"])

    assert dbtk_progress.read_genome_ids(rows) == ["G1", "G2"]


def test_count_done_requires_mw_s(tmp_path):
    bins = make_bins(tmp_path, ["G1"])
    (bins / "G2").mkdir()
    (bins / "G2" / "genes.faa").write_text(">p1\nMAA\n")

    assert dbtk_progress.count_done(bins, ["G1", "G2", "G3"]) == 1


def test_count_done_ignores_outputs_from_an_earlier_run(tmp_path):
    bins = make_bins(tmp_path, ["G1"])
    os.utime(bins / "G1" / "mw_s.txt", (1000, 1000))

    assert dbtk_progress.count_done(bins, ["G1"]) == 1
    assert dbtk_progress.count_done(bins, ["G1"], since=2000) == 0


def test_watch_stops_as_soon_as_every_genome_is_done(tmp_path):
    ids = ["G1", "G2"]
    bins = make_bins(tmp_path, ids)

    done = dbtk_progress.watch(ids, bins, pid=os.getpid(), interval=0, bar=quiet_bar(2))

    assert done == 2


def test_watch_does_a_final_scan_when_the_process_exits(tmp_path):
    ids = ["G1", "G2"]
    bins = make_bins(tmp_path, ["G1"])
    finished = subprocess.Popen([sys.executable, "-c", "pass"])
    finished.wait()

    done = dbtk_progress.watch(
        ids, bins, pid=finished.pid, interval=0, bar=quiet_bar(2)
    )

    assert done == 1


def test_watch_ignores_leftovers_from_an_earlier_run(tmp_path):
    ids = ["G1", "G2"]
    bins = make_bins(tmp_path, ["G1"])
    os.utime(bins / "G1" / "mw_s.txt", (1000, 1000))
    finished = subprocess.Popen([sys.executable, "-c", "pass"])
    finished.wait()

    done = dbtk_progress.watch(
        ids, bins, pid=finished.pid, interval=0, bar=quiet_bar(2)
    )

    assert done == 0


def test_watch_reports_progress_through_the_bar(tmp_path):
    ids = ["G1", "G2"]
    bins = make_bins(tmp_path, ids)
    stream = io.StringIO()
    bar = progress_bar.ProgressBar("dbtk", 2, stream=stream)

    dbtk_progress.watch(ids, bins, pid=os.getpid(), interval=0, bar=bar)

    assert "2/2" in stream.getvalue()
