"""Rise-rate thermal guard (2026-12-22). Pure logic with monotonic time input.
- wait if (temp - min in last window_s) >= rise_max_c
- abort if (temp - min in last abort_window_s) >= rise_abort_c
"""
from __future__ import annotations

from collections import deque


class RiseGuard:
    OK = "ok"
    WAIT = "wait"
    ABORT = "abort"

    def __init__(self, window_s: float = 10.0, rise_max_c: float = 3.0,
                 rise_abort_c: float = 15.0, abort_window_s: float = 10.0,
                 abort_min_c: float = 78.0):
        self.window_s = float(window_s)
        self.rise_max_c = float(rise_max_c)
        self.rise_abort_c = float(rise_abort_c)
        self.abort_window_s = float(abort_window_s)
        self.abort_min_c = float(abort_min_c)
        self.hist: deque[tuple[float, float]] = deque()

    def enabled(self) -> bool:
        return (self.window_s > 0 and self.rise_max_c > 0) or \
               (self.abort_window_s > 0 and self.rise_abort_c > 0)

    def reset(self) -> None:
        self.hist.clear()

    def _rise(self, now: float, win: float, min_c: float = 0.0) -> float:
        if win <= 0 or not self.hist:
            return 0.0
        cur = self.hist[-1][1]
        if min_c > 0 and cur < min_c:
            return 0.0
        vals = [v for t, v in self.hist
                if t >= now - win and t <= now + 1e-9 and (min_c <= 0 or v >= min_c)]
        if not vals:
            return 0.0
        return cur - min(vals)

    def update(self, now: float, temp_c: float) -> str:
        if not self.enabled():
            return self.OK
        self.hist.append((float(now), float(temp_c)))
        keep = max(self.window_s, self.abort_window_s, 1.0)
        while self.hist and self.hist[0][0] < now - keep - 1.0:
            self.hist.popleft()
        ra = self._rise(now, self.abort_window_s if self.abort_window_s > 0 else self.window_s,
                        self.abort_min_c)
        if self.rise_abort_c > 0 and ra >= self.rise_abort_c:
            return self.ABORT
        rw = self._rise(now, self.window_s if self.window_s > 0 else self.abort_window_s)
        if self.rise_max_c > 0 and rw >= self.rise_max_c:
            return self.WAIT
        return self.OK
