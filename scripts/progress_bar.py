"""Progress reporting for batch runs.

The bar redraws a single line on a TTY and falls back to periodic lines when
stderr is redirected to a log. Set ``NO_PROGRESS=1`` to silence it.
"""

import os
import sys
import time

BAR_WIDTH = 20
TAG_WIDTH = 12
MIN_RENDER_INTERVAL = 0.2
LOG_INTERVAL = 60.0


def format_duration(seconds):
    if seconds < 90:
        return f"{seconds:.0f}s"
    if seconds < 5400:
        return f"{seconds / 60:.1f}min"
    return f"{seconds / 3600:.1f}h"


def format_rate(rate):
    if rate <= 0:
        return "-"
    if rate >= 0.1:
        return f"{rate:.1f}/s"
    return f"{rate * 60:.1f}/min"


class ProgressBar:
    def __init__(self, label, total, stream=None, enabled=None, interval=None):
        self.label = label
        self.total = total
        self.stream = stream if stream is not None else sys.stderr
        self.enabled = enabled
        if self.enabled is None:
            self.enabled = os.environ.get("NO_PROGRESS") != "1"
        self.tty = bool(getattr(self.stream, "isatty", lambda: False)())
        self.interval = MIN_RENDER_INTERVAL if interval is None else interval
        self.done = 0
        self.failed = 0
        self.started = time.monotonic()
        self._last_render = 0.0
        self._last_milestone = -1
        self._width = 0
        self._last_done = None

    def update(self, done, failed=0, force=False):
        self.done = done
        self.failed = failed
        if not self.enabled:
            return
        line = self._line()
        now = time.monotonic()
        if self.tty:
            if force or now - self._last_render >= self.interval:
                self._render(line)
                self._last_render = now
            return
        milestone = int(done * 10 / self.total) if self.total else 10
        if (
            force
            or milestone > self._last_milestone
            or now - self._last_render >= LOG_INTERVAL
        ):
            print(line, file=self.stream, flush=True)
            self._last_milestone = milestone
            self._last_render = now
            self._last_done = done

    def finish(self):
        if not self.enabled:
            return
        line = self._line()
        if self.tty:
            self._render(line)
            self.stream.write("\n")
            self.stream.flush()
            self._width = 0
        elif self.done != self._last_done:
            print(line, file=self.stream, flush=True)
            self._last_done = self.done

    def _line(self):
        percent = self.done / self.total if self.total else 1.0
        filled = min(BAR_WIDTH, int(round(BAR_WIDTH * percent)))
        bar = "#" * filled + "-" * (BAR_WIDTH - filled)
        tag = f"[{self.label}]"
        parts = [
            f"{tag:<{TAG_WIDTH}} [{bar}] "
            f"{self.done}/{self.total} {percent * 100:3.0f}%"
        ]
        if 0 < self.done < self.total:
            elapsed = max(time.monotonic() - self.started, 1e-9)
            rate = self.done / elapsed
            parts.append(format_rate(rate))
            parts.append(f"ETA {format_duration((self.total - self.done) / rate)}")
        if self.failed:
            parts.append(f"{self.failed} failed")
        return "  ".join(parts)

    def _render(self, line):
        padding = " " * max(0, self._width - len(line))
        self.stream.write("\r" + line + padding)
        self.stream.flush()
        self._width = len(line)
