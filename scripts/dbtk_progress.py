"""Track GPMsDB-dbtk progress by watching the per-genome output directories."""

import argparse
import os
import stat
import time
from pathlib import Path

from progress_bar import ProgressBar

POLL_INTERVAL = 5.0


def read_genome_ids(rows_path):
    ids = []
    with Path(rows_path).open(newline="") as handle:
        for line in handle:
            if not line.strip():
                continue
            ids.append(line.split("\t")[0])
    return ids


def count_done(bins_dir, genome_ids, since=None):
    bins_dir = Path(bins_dir)
    count = 0
    for genome_id in genome_ids:
        try:
            info = (bins_dir / genome_id / "mw_s.txt").stat()
        except FileNotFoundError:
            continue
        if not stat.S_ISREG(info.st_mode):
            continue
        if since is not None and info.st_mtime < since:
            continue
        count += 1
    return count


def pid_alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def watch(genome_ids, bins_dir, pid, interval=POLL_INTERVAL, bar=None):
    total = len(genome_ids)
    bar = bar or ProgressBar("dbtk", total)
    # Ignore outputs left by earlier runs, with a small margin for the gap
    # between launching dbtk and this watcher starting.
    since = time.time() - 1.0
    done = 0
    while True:
        done = count_done(bins_dir, genome_ids, since)
        bar.update(done)
        if done >= total:
            break
        if not pid_alive(pid):
            done = count_done(bins_dir, genome_ids, since)
            break
        time.sleep(interval)
    bar.update(done)
    bar.finish()
    return done


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", required=True, type=Path)
    parser.add_argument("--bins", required=True, type=Path)
    parser.add_argument("--pid", required=True, type=int)
    parser.add_argument("--interval", type=float, default=POLL_INTERVAL)
    args = parser.parse_args(argv)

    watch(
        read_genome_ids(args.rows),
        args.bins,
        pid=args.pid,
        interval=args.interval,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
