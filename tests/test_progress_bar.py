import io

import progress_bar

class TtyStream(io.StringIO):
    def isatty(self):
        return True


def test_non_tty_prints_a_line_at_each_tenth():
    stream = io.StringIO()
    bar = progress_bar.ProgressBar("dbtk", 4, stream=stream)

    for done in range(1, 5):
        bar.update(done)
    bar.finish()

    lines = stream.getvalue().splitlines()
    assert len(lines) == 4
    assert "1/4" in lines[0]
    assert "25%" in lines[0]
    assert "4/4" in lines[-1]
    assert "100%" in lines[-1]


def test_tty_redraws_in_place_and_finishes_with_a_newline():
    stream = TtyStream()
    bar = progress_bar.ProgressBar("signalp", 10, stream=stream, interval=0)

    bar.update(3)
    bar.finish()

    output = stream.getvalue()
    assert output.startswith("\r")
    assert "[signalp]" in output
    assert "3/10" in output
    assert output.endswith("\n")


def test_stage_label_is_the_line_prefix():
    stream = io.StringIO()
    bar = progress_bar.ProgressBar("annotation", 4, stream=stream)

    bar.update(2, force=True)

    line = stream.getvalue().splitlines()[-1]
    assert line.startswith("[annotation]")


def test_bar_fills_proportionally():
    stream = io.StringIO()
    bar = progress_bar.ProgressBar("dbtk", 4, stream=stream)

    bar.update(2, force=True)

    line = stream.getvalue().splitlines()[-1]
    bar_text = line.split("[")[2].split("]")[0]
    assert bar_text == "#" * (progress_bar.BAR_WIDTH // 2) + "-" * (
        progress_bar.BAR_WIDTH // 2
    )


def test_no_progress_silences_the_bar(monkeypatch):
    monkeypatch.setenv("NO_PROGRESS", "1")
    stream = io.StringIO()
    bar = progress_bar.ProgressBar("dbtk", 4, stream=stream)

    bar.update(2)
    bar.finish()

    assert stream.getvalue() == ""


def test_failed_count_is_shown():
    stream = io.StringIO()
    bar = progress_bar.ProgressBar("signalp", 10, stream=stream)

    bar.update(5, failed=2, force=True)

    assert "2 failed" in stream.getvalue()


def test_finish_does_not_repeat_the_last_line():
    stream = io.StringIO()
    bar = progress_bar.ProgressBar("dbtk", 2, stream=stream)

    bar.update(2, force=True)
    bar.finish()

    assert stream.getvalue().count("2/2") == 1


def test_finish_prints_a_final_value_that_was_not_logged():
    stream = io.StringIO()
    bar = progress_bar.ProgressBar("dbtk", 100, stream=stream)

    bar.update(5, force=True)
    bar.update(6)
    bar.finish()

    lines = stream.getvalue().splitlines()
    assert len(lines) == 2
    assert "5/100" in lines[0]
    assert "6/100" in lines[1]


def test_durations_are_formatted_readably():
    assert progress_bar.format_duration(30) == "30s"
    assert progress_bar.format_duration(600) == "10.0min"
    assert progress_bar.format_duration(7200) == "2.0h"
