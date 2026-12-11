"""R2 red-team: independent re-implementation of the acceptance test for a cert spec.
Differences from cert.py: matrices built by explicit truncated polynomial algebra (exact) and compared with
the closed formula; scalar weights from an explicit spin/pair energy; minorant re-checked by direct powers;
trial vectors from plain power iteration (own start); Collatz bounds with per-operation outward rounding
(numpy nextafter after every multiply/add), no BLAS in the checked pass.
usage: python redteam.py spec.json [trial_IDX.npy]
v2 change (only): the exact minorant check runs to the first M >= 400 with q_i <= (M/(M+1))^2 for every tail
(v1 hard-coded M = 400, which slower tails violate); same monotonicity argument beyond M.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '4')
import sys, json, math, time
from fractions import Fraction as F
from decimal import Decimal, getcontext, ROUND_FLOOR, ROUND_CEILING
import numpy as np
getcontext().prec = 70
t0 = time.time()
spec = json.load(open(sys.argv[1]))
R = int(spec['R']); BETA = F(spec['beta']); U = F(spec['u']); S0 = F(spec['s0'])

def dy(x):  # dyadic floor 2^-100, same rule as the spec semantics
    x = F(x); return F((x.numerator << 100) // x.denominator, 1 << 100)
tails = []
for t in spec['tails']:
    q = dy((-Decimal(t['c'])).exp()); a = dy(Decimal(t['a'])); P = int(t['P'])
    tails.append((q, a, P))

# minorant, direct: G_r r^2 <= 1 for r in (R, RMAX], and analytic monotone tail beyond
RMAX = 400
while any(q > F(RMAX, RMAX + 1) ** 2 for q, a, P in tails):
    RMAX += 1
for r in range(R + 1, RMAX + 1):
    G = sum((a * q ** (r - R - 1) for q, a, P in tails), F(0))
    assert G * r * r <= 1, r
for q, a, P in tails:
    assert q <= F(RMAX, RMAX + 1) ** 2  # r^2 q^r nonincreasing for r >= RMAX

# field: sum_{r>R} 1/r^2 = sum_{R<r<=Q} 1/r^2 + sum_{r>Q} 1/r^2, and sum_{r>Q} 1/r^2 < sum 1/(r^2-1/4) = 1/(Q+1/2)
Q = 3000
tail_up = sum((F(1, r * r) for r in range(R + 1, Q + 1)), F(0)) + F(2, 2 * Q + 1)
missing = tail_up - sum((a / (1 - q) for q, a, P in tails), F(0))
assert missing > 0
H = 2 * BETA * U * missing

# matrices by explicit polynomial algebra
def polymul(p1, p2, n):
    out = [F(0)] * n
    for i, x in enumerate(p1):
        if x:
            for j, y in enumerate(p2):
                if i + j < n: out[i + j] += x * y
    return out
mats = []; deltas = []; bs = []
for q, a, P in tails:
    b = BETA * a / (1 - q); A = 4 * b / (1 - q); n = P + 1; bs.append(b)
    assert A < P + 2
    # delta = sum_{j>P} A^j/j! bounded by geometric tail
    deltas.append(A ** (P + 1) / math.factorial(P + 1) / (1 - A / (P + 2)))
    M = {}
    for d in (0, 1):
        for e in (-1, 1):
            s = 4 * b if e == 1 else F(0)
            expo = [s ** k / math.factorial(k) for k in range(n)]
            lin = [(1 - q) * d, q]
            Mx = np.zeros((n, n), dtype=object)
            powj = [F(1)] + [F(0)] * (n - 1)
            for j in range(n):
                col = polymul(expo, powj, n)  # [y^i] e^{sy}(qy+(1-q)d)^j, i<n
                for i in range(n):
                    Mx[i, j] = F(math.factorial(i), math.factorial(j)) * A ** (j - i) * col[i]
                powj = polymul(powj, lin, n)
            M[(d, e)] = Mx
    mats.append(M)
DELTA = sum(deltas, F(0))
BSUM = sum(bs, F(0))

# compare with cert.py closed formula (B.4)
def closed(q, a, P, d, e):
    b = BETA * a / (1 - q); A = 4 * b / (1 - q); n = P + 1
    shift = (1 - q) * d; slope = 4 * b if e == 1 else F(0)
    return [[F(math.factorial(i), math.factorial(j)) * A ** (j - i) *
             sum((math.comb(j, k) * q ** k * shift ** (j - k) * slope ** (i - k) / math.factorial(i - k)
                  for k in range(min(i, j) + 1)), F(0)) for j in range(n)] for i in range(n)]
for (q, a, P), M in zip(tails, mats):
    for key in M:
        C = closed(q, a, P, *key)
        assert all(M[key][i, j] == C[i][j] for i in range(P + 1) for j in range(P + 1))
print(json.dumps(dict(stage='exact checks passed', delta=float(DELTA), missing=float(missing), secs=round(time.time() - t0))), flush=True)

def iv(x):
    v = float(x); return np.nextafter(v, -np.inf), np.nextafter(v, np.inf)
MLO = [{k: np.vectorize(lambda z: max(0.0, iv(z)[0]) if z else 0.0)(m).astype(float) for k, m in M.items()} for M in mats]
MHI = [{k: np.vectorize(lambda z: iv(z)[1] if z else 0.0)(m).astype(float) for k, m in M.items()} for M in mats]
MF = [{k: np.vectorize(float)(m).astype(float) for k, m in M.items()} for M in mats]
SHAPE = tuple(P + 1 for q, a, P in tails); K = len(tails)
N = 1 << R; HALF = N // 2

# weights from explicit energy: spins sigma_r (r=1 newest .. R oldest) = 2*bit-1; appended spin e.
def exponent(state, e, field):
    sig = [2 * ((state >> (r - 1)) & 1) - 1 for r in range(1, R + 1)]
    near = sum((BETA * F(1, r * r) * e * s for r, s in zip(range(1, R + 1), sig)), F(0))
    const = BETA * sum((F(1, r * r) for r in range(1, R + 1)), F(0))   # per-step constant (cancels)
    d = (sig[R - 1] + 1) // 2
    return field * e + near - const - BSUM * e - 2 * BSUM * d

def weights(field):
    lo = {1: np.empty(N), -1: np.empty(N)}; hi = {1: np.empty(N), -1: np.empty(N)}
    for s in range(N):
        for e in (1, -1):
            x = exponent(s, e, field); xd = Decimal(x.numerator) / Decimal(x.denominator)
            v = xd.exp()
            lo[e][s] = np.nextafter(float(v), -np.inf); hi[e][s] = np.nextafter(float(v), np.inf)
    return lo, hi

def tens(v, Ms, key, rnd=None):
    for ax in range(K):
        m = Ms[ax][key]; n = SHAPE[ax]
        vv = np.moveaxis(v, ax + 1, -1)
        if rnd is None:
            out = vv @ m.T
        else:
            out = np.zeros_like(vv)
            for i in range(n):
                acc = np.zeros(vv.shape[:-1])
                for j in range(n):
                    if m[i, j]:
                        acc = rnd(acc + rnd(vv[..., j] * m[i, j]))
                out[..., i] = acc
        v = np.moveaxis(out, -1, ax + 1)
    return v

def step(v, W, Ms, rnd=None, CH=64):
    wlo = W; out = np.empty_like(v)
    for d in (0, 1):
        for f in range(0, HALF, CH):
            l = min(f + CH, HALF); sl = slice(d * HALF + f, d * HALF + l)
            ex = (slice(None),) + (None,) * K
            p = tens(v[2 * f + 1:2 * l:2], Ms, (d, 1), rnd); m = tens(v[2 * f:2 * l:2], Ms, (d, -1), rnd)
            if rnd is None:
                out[sl] = W[1][sl][ex] * p + W[-1][sl][ex] * m
            else:
                out[sl] = rnd(rnd(W[1][sl][ex] * p) + rnd(W[-1][sl][ex] * m))
    return out

down = lambda x: np.nextafter(x, -np.inf); up = lambda x: np.nextafter(x, np.inf)
lam = []
v = np.ones((N,) + SHAPE)
for idx, field in enumerate((H, H + S0)):
    if len(sys.argv) > 2:  # optional start vectors (no proof burden)
        v = np.load(sys.argv[2].replace('IDX', str(idx))).astype(float)
    lo, hi = weights(field)
    Wm = {e: 0.5 * (lo[e] + hi[e]) for e in (1, -1)}
    for it in range(1, 100001):
        o = step(v, Wm, MF, CH=1024); r = o / v; a_, b_ = float(r.min()), float(r.max())
        v = o / o.max()
        if it % 50 == 0: print(json.dumps(dict(field=idx, it=it, width=b_ - a_, secs=round(time.time() - t0))), flush=True)
        if b_ - a_ < 3e-10: break  # Collatz width needed ~1e-9 vs ratio margin 4.6e-8
    L = step(v, lo, MLO, down); Uv = step(v, hi, MHI, up)
    llo = float(np.min(down(L / v))); lhi = float(np.max(up(Uv / v)))
    lam.append((llo, lhi))
    print(json.dumps(dict(field=idx, iters=it, lam=[llo, lhi], secs=round(time.time() - t0))), flush=True)

ratio = F(lam[1][1]) / F(lam[0][0]) / (1 - DELTA)
term = F(1); thr = F(1)
for k in range(1, 25):
    term *= S0 * U / k; thr += term
ok = ratio < thr and 2 * BETA * U * U < 1
print(json.dumps(dict(success=bool(ok), margin=float(thr - ratio), secant_upper=math.log(float(ratio)) / float(S0),
                      secs=round(time.time() - t0))), flush=True)
