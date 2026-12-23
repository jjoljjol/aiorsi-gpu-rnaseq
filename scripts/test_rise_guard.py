#!/usr/bin/env python3
"""Mock-temperature unit test for run_full_gpu RiseGuard (no hardware access).
Defaults: wait 10s/+3C; abort 10s/+15C only when Tctl >= 78C.
"""
from rise_guard import RiseGuard

fails = 0


def check(cond: bool, name: str) -> None:
    global fails
    print(("PASS " if cond else "FAIL ") + name)
    if not cond:
        fails += 1


# 1) Cold warmup 47 -> 66 C in 25 s: waits, never aborts
g = RiseGuard(10, 3, 15, 10, 78)
aborted = False
for i in range(51):
    t = i * 0.5
    r = g.update(t, 47.0 + 0.76 * t)
    if r == RiseGuard.ABORT:
        aborted = True
check(not aborted and r == RiseGuard.WAIT, "warmup 47->66C/25s waits, no abort")

# 2) Normal ramp 70 -> 85 C over 30 s: not an abort
g = RiseGuard(10, 3, 15, 10, 78)
aborted = False
for i in range(61):
    t = i * 0.5
    r = g.update(t, 70.0 + 0.5 * t)
    if r == RiseGuard.ABORT:
        aborted = True
check(not aborted, "normal ramp 70->85C/30s does not abort")

# 3) 10 s surge above 78 C: 78 -> 95 C in 5 s -> abort
g = RiseGuard(10, 3, 15, 10, 78)
r = RiseGuard.OK
for i in range(11):
    t = i * 0.5
    r = g.update(t, 78.0 + 3.4 * t)
check(r == RiseGuard.ABORT, "10s surge 78->95C -> abort")

# 4) First crossing of 78 C after warmup does not abort
g = RiseGuard(10, 3, 15, 10, 78)
g.update(0.0, 47.0)
g.update(10.0, 70.0)
check(g.update(15.0, 80.0) != RiseGuard.ABORT, "first crossing of 78C does not abort")

# 5) Slow rise below 78 -> ok
g = RiseGuard(10, 3, 15, 10, 78)
r = RiseGuard.OK
for i in range(121):
    r = g.update(i * 0.5, 50.0 + 0.15 * (i * 0.5))
check(r == RiseGuard.OK, "slow +0.15C/s -> ok")

# 6) Sustained +0.3 C/s above 78 (no 10 s surge): never aborts
g = RiseGuard(10, 3, 15, 10, 78)
aborted = False
for i in range(61):
    t = i * 0.5
    r = g.update(t, 78.0 + 0.3 * t)
    if r == RiseGuard.ABORT:
        aborted = True
check(not aborted, "sustained +0.3C/s above 78C does not abort")

# 7) Wait then cool -> ok
g = RiseGuard(10, 3, 15, 10, 78)
g.update(0.0, 50.0)
check(g.update(2.0, 56.0) == RiseGuard.WAIT, "wait at +6C")
check(g.update(3.0, 52.0) == RiseGuard.OK, "cooling resets rise -> ok")

# 8) abort_min_c = 0 restores old behavior
g = RiseGuard(10, 3, 15, 10, 0)
for i in range(11):
    r = g.update(float(i), 50.0 + 2.0 * i)
check(r == RiseGuard.ABORT, "abort_min=0: 50->70C/10s -> abort")

# 9) Disabled
g = RiseGuard(0, 0, 0, 0, 78)
g.update(0.0, 40.0)
check(g.update(1.0, 99.0) == RiseGuard.OK, "disabled -> ok")

print("RESULT " + ("FAIL" if fails else "PASS"))
raise SystemExit(1 if fails else 0)
