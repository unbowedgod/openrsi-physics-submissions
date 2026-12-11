"""Checks for the underflow guard in bb5.fmax / bb5.hpt_hi and the lo <= hi assertion in bb5.frange
(added after the referee report of 2026-12-11; see referee_report.md, finding 1).
1. The referee's failing inputs now give +inf upper bounds and an interval with lo <= hi.
2. Random rectangles with endpoints from 1e-320 to 1: every frange interval contains f at its corners and at random
   points, with f evaluated in 200-bit mpmath (doubles would underflow).
3. The assertion fires on NaN input.
"""
import numpy as np, mpmath as mp
import bb5

mp.mp.prec = 200
inf = np.inf
assert bb5.fmax(0.0, 1.0, 1e-200, 2e-200) == inf
lo, hi = bb5.frange(0.0, 1.0, 1e-200, 2e-200)
assert lo <= hi and hi == inf
assert bb5.fmax(1e-200, 1.0, -1e-300, 1e-300) == inf
print('referee inputs: fmax(0,1,1e-200,2e-200) =', bb5.fmax(0.0, 1.0, 1e-200, 2e-200),
      '| frange =', (lo, hi), '| fmax(1e-200,1,-1e-300,1e-300) =', bb5.fmax(1e-200, 1.0, -1e-300, 1e-300))

def f(a, b):
    a = mp.mpf(a); b = mp.mpf(b)
    return a / (a * a + b * b) ** mp.mpf(1.5)

rng = np.random.default_rng(11)
n = bad = 0
for t in range(20000):
    v = np.sort(rng.choice([-1, 1], 4) * 10.0 ** rng.uniform(-320, 0, 4))
    a1, a2 = (v[0], v[1]) if rng.random() < 0.5 else (v[0], v[3])
    b1, b2 = sorted(rng.choice([-1, 1], 2) * 10.0 ** rng.uniform(-320, 0, 2))
    if a1 <= 0.0 <= a2 and b1 <= 0.0 <= b2:
        continue                      # contains the origin: never passed to frange
    lo, hi = bb5.frange(a1, a2, b1, b2); n += 1
    pts = [(a1, b1), (a1, b2), (a2, b1), (a2, b2)] + [(a1 + (a2 - a1) * rng.random(), b1 + (b2 - b1) * rng.random()) for _ in range(4)]
    for a, b in pts:
        if a == 0.0 and b == 0.0:
            continue
        if not (mp.mpf(lo) <= f(a, b) <= mp.mpf(hi)):
            bad += 1; print('VIOLATION', (a1, a2, b1, b2), (lo, hi), (a, b)); break
print('tiny rectangles:', n, 'checked, violations:', bad)
assert bad == 0

try:
    bb5.frange(np.nan, np.nan, np.nan, np.nan)
    raise SystemExit('FAIL: assertion did not fire on NaN input')
except AssertionError as e:
    print('assertion fires on NaN input:', e)
print('test_underflow: OK')
