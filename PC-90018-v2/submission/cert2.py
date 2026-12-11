"""Certified lower bound beta_c > beta for the 1/r^2 Ising chain (k-tail generalization of
Douglas-Mghirbi, Zenodo 24665146 v2.0.0, Appendix B.2, Lemmas B.4-B.6, Prop. B.7).
v2: any number k of tails; trial vectors from a numba kernel + Krylov-Schur + power polish (kern2.py, ks.py;
no proof burden); the checked Collatz pass and every acceptance step are unchanged from v1 except that the
a priori rounding count is written for k tails (k+1 input factors, k+1 products).

usage: python cert2.py spec.json [start_IDX.npy]   (optional start vectors, e.g. from an earlier run; no proof burden)
spec: {"R":11,"beta":"634/1000","u":"...","s0":"1/20000",
       "tails":[{"c":"0.046","a":"0.00170973...","P":20}, ...]}
Every acceptance step is exact rational arithmetic, or binary64 with an a priori relative error bound
for sums of nonnegative products (any summation order, FMA or not). Floats/BLAS/ARPACK only choose
trial vectors. Writes <spec>.cert.json.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '6'); os.environ.setdefault('NUMBA_NUM_THREADS', '6')
import sys, json, math, time, hashlib
from fractions import Fraction as F
from decimal import Decimal, getcontext
import numpy as np

t0 = time.time()
sys.set_int_max_str_digits(0)  # exact deltas with P ~ 25 exceed the default 4300-digit str limit (record only)
spec_path = sys.argv[1]
spec = json.load(open(spec_path))
R = int(spec['R']); BETA = F(spec['beta']); U = F(spec['u']); S0 = F(spec['s0'])
assert R >= 2 and 2 * BETA * U * U < 1
getcontext().prec = 60
BITS = 100

def dyadic_floor(x):  # x: Fraction or Decimal -> Fraction k/2^BITS <= x
    x = F(x)
    return F((x.numerator << BITS) // x.denominator, 1 << BITS)

# ---- tails: q_i = dyadic below exp(-c_i), a_i = dyadic below the LP weight (both exact rationals) ----
tails = []
for t in spec['tails']:
    q = dyadic_floor((-Decimal(t['c'])).exp())
    a = dyadic_floor(Decimal(t['a']))
    P = int(t['P'])
    assert 0 < q < 1 and a > 0
    b = BETA * a / (1 - q); A = 4 * b / (1 - q)
    assert A < P + 2
    term = A ** (P + 1) / math.factorial(P + 1)
    delta = term / (1 - A / (P + 2))
    tails.append(dict(q=q, a=a, P=P, b=b, A=A, delta=delta))
K = len(tails)
DELTA = sum((t['delta'] for t in tails), F(0))
assert DELTA < F(1, 10**6)

# ---- minorant: G_r = sum_i a_i q_i^(r-R-1) <= 1/r^2 for all r > R (exact) ----
# r^2 q^r is nonincreasing for r >= M when q <= (M/(M+1))^2; check exactly up to such M.
M = R + 1
while any(t['q'] > F(M, M + 1) ** 2 for t in tails):
    M += 1
pw = [F(1)] * K
for r in range(R + 1, M + 1):
    G = sum((t['a'] * p for t, p in zip(tails, pw)), F(0))
    assert G * r * r <= 1, ('minorant fails at', r)
    pw = [p * t['q'] for p, t in zip(pw, tails)]
# for r >= M every term a_i q_i^(r-R-1) r^2 is nonincreasing, so G_r r^2 <= G_M M^2 <= 1.

# ---- field: eta = 2 beta sum_r (J_r - G_r) <= 2 beta * missing_upper ----
HR = sum((F(1, r * r) for r in range(1, R + 1)), F(0))
MZ = 4096; Z = 1 << 90
zeta_up = F(sum((Z + r * r - 1) // (r * r) for r in range(1, MZ + 1)), Z) + F(1, MZ)  # sum_{r>MZ} 1/r^2 < 1/MZ
missing = zeta_up - HR - sum((t['a'] / (1 - t['q']) for t in tails), F(0))
assert missing > 0
H = 2 * BETA * U * missing
BSUM = sum((t['b'] for t in tails), F(0))

# ---- exact tensor matrices (B.4), one per tail and (d,e) ----
def tail_mats(t):
    q, A, b, P = t['q'], t['A'], t['b'], t['P']; n = P + 1; out = {}
    fac = [math.factorial(i) for i in range(n + 1)]
    for d in (0, 1):
        for e in (-1, 1):
            shift = (1 - q) * d; slope = 4 * b if e == 1 else F(0)
            Mx = [[F(0)] * n for _ in range(n)]
            for i in range(n):
                for j in range(n):
                    s = F(0)
                    for k in range(min(i, j) + 1):
                        s += math.comb(j, k) * q ** k * shift ** (j - k) * slope ** (i - k) / fac[i - k]
                    Mx[i][j] = F(fac[i], fac[j]) * A ** (j - i) * s
                    assert Mx[i][j] >= 0
            out[(d, e)] = Mx
    return out
CEX = [tail_mats(t) for t in tails]
CFL = [{k: np.array([[float(x) for x in row] for row in m]) for k, m in c.items()} for c in CEX]
SHAPE = tuple(t['P'] + 1 for t in tails)
# underflow guard: the a priori relative error model needs every product to stay normal
# smallest nonzero entry per tail; any term = weight(>e^-4) * prod_i entry_i * v(>1e-60) must stay > 1e-300 (normal)
MINENT = [min(float(x) for m in c.values() for row in m for x in row if x) for c in CEX]
assert math.prod(MINENT) * 1e-60 * math.exp(-4) > 1e-300, MINENT
N = 1 << R; HALF = N // 2

# ---- scalar weights, exact exponent, correctly rounded Decimal exp ----
def weight_table(field):
    """returns float arrays wp, wm (index = state) and checks relative error <= 2^-52 each."""
    wp = np.empty(N); wm = np.empty(N)
    cache = {}
    for s in range(N):
        bits = [(s >> (r - 1)) & 1 for r in range(1, R + 1)]
        bs = sum((2 * BETA / (r * r) for r, bt in zip(range(1, R + 1), bits) if bt), F(0))
        old = bits[R - 1]
        ep = bs - 2 * BETA * HR + field - BSUM - 2 * BSUM * old
        em = -bs - field + BSUM - 2 * BSUM * old
        assert abs(ep) < 4 and abs(em) < 4
        for arr, x in ((wp, ep), (wm, em)):
            v = (Decimal(x.numerator) / Decimal(x.denominator)).exp()  # rel. err <= 1e-58
            arr[s] = float(v)  # + half-ulp rounding: total relative error < 2^-52
    return wp, wm

def tens(v, key):
    v = v @ CFL[-1][key].T
    for ax in range(K - 2, -1, -1):
        D = SHAPE[ax]; rest = int(np.prod(SHAPE[ax + 1:]))
        v = (CFL[ax][key] @ v.reshape(-1, D, rest)).reshape(v.shape)
    return v

CH = max(1, (1 << 19) // int(np.prod(SHAPE)))
EX = (slice(None),) + (None,) * K
def apply(v, w, ratios=False):
    wp, wm = w; out = None if ratios else np.empty_like(v); lo, hi = math.inf, 0.0
    for d in (0, 1):
        for f in range(0, HALF, CH):
            l = min(f + CH, HALF); sl = slice(d * HALF + f, d * HALF + l)
            y = wp[sl][EX] * tens(v[2 * f + 1:2 * l:2], (d, 1)) + wm[sl][EX] * tens(v[2 * f:2 * l:2], (d, -1))
            if ratios:
                r = y / v[sl]; lo = min(lo, float(r.min())); hi = max(hi, float(r.max()))
            else:
                out[sl] = y
    return (lo, hi) if ratios else out

# a priori error: each term of each output entry passes through at most DEPTH roundings
# (inputs: weight 1, K matrix entries, vector entry exact; products K+1; sums <= sum(SHAPE)+1; final ratio 1)
DEPTH = 2 * (K + 1) + sum(SHAPE) + 2 + 1
GAMMA = F(1) + F(1, 1 << 52)  # per-input relative error bound for weight and matrix entries (<= 1 ulp)
UNIT = F(1) + F(1, 1 << 53)
INFL = GAMMA ** (K + 1) * UNIT ** DEPTH  # computed/exact within [1/INFL, INFL]

def perron(w, v0):
    """trial vector only (no proof burden): numba kernel, Krylov-Schur, then power polish."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # kern2.py, ks.py ship beside this file
    from kern2 import apply_k2
    from ks import perron_ks
    Dm = max(SHAPE); mats = np.zeros((4, K, Dm, Dm))
    for ax in range(K):
        for d in (0, 1):
            for ei, e in ((0, -1), (1, 1)):
                m = CFL[ax][(d, e)]; mats[2 * d + ei, ax, :m.shape[0], :m.shape[1]] = m
    dims = np.array(SHAPE, dtype=np.int64); T = int(np.prod(SHAPE)); wp, wm = w
    out = np.empty((N, T)); CB = max(1, min(16, N // 24))
    def mv(x):
        apply_k2(x.reshape(N, T), wp, wm, mats, dims, out, CB); return out.ravel().copy()
    lam, v, nmv = perron_ks(mv, N * T, None if v0 is None else v0.ravel(), tol=float(os.environ.get('KSTOL', '1e-12')),
                            m=int(os.environ.get('NCV', '12')), p=min(5, max(2, int(os.environ.get('NCV', '12')) // 2)))
    v = np.maximum(v, 1e-300)
    for it in range(int(os.environ.get('POLISH', '2000'))):
        o = mv(v); r = o / v; lo, hi = float(r.min()), float(r.max())
        if hi - lo < float(os.environ.get('WIDTH', '2e-12')): break
        v = o / o.max(); v = np.maximum(v, 1e-300)
    print(json.dumps(dict(stage='trial', ks_matvecs=nmv, polish=it, width=hi - lo, secs=round(time.time() - t0))), flush=True)
    return v.reshape((N,) + SHAPE)

records = []; v = None
for idx, field in enumerate((H, H + S0)):
    w = weight_table(field)
    if len(sys.argv) > 2:
        v = np.load(sys.argv[2].replace('IDX', str(idx)))
    v = perron(w, v)
    assert np.all(np.isfinite(v)) and v.min() > 1e-60 and v.max() <= 1  # see MINENT guard
    np.save(spec_path.replace('.json', '') + f'_trial{idx}.npy', v)  # float64 start vectors for replays (no proof burden)
    lo, hi = apply(v, w, ratios=True)
    Llow = F(lo) / INFL; Uhigh = F(hi) * INFL   # outward Collatz bounds on the Perron root of S_h
    records.append(dict(field=str(field), lam_low=str(Llow), lam_high=str(Uhigh), lo=lo, hi=hi,
                        trial_sha256=hashlib.sha256(v.tobytes()).hexdigest()))
    print(json.dumps(dict(field=idx, lam=[lo, hi], secs=round(time.time() - t0))), flush=True)

L0 = F(records[0]['lam_low']); U1 = F(records[1]['lam_high'])
ratio = U1 / ((1 - DELTA) * L0)
term = F(1); thr = F(1)
for k in range(1, 25):
    term *= S0 * U / k; thr += term
ok = ratio < thr and 1 - 2 * BETA * U * U > 0
res = dict(min_matrix_entry=MINENT, R=R, beta=str(BETA), u=str(U), s0=str(S0), shape=SHAPE, minorant_checked_to=M,
           tails=[{k2: str(x) for k2, x in t.items()} for t in tails], delta=str(DELTA), missing_upper=float(missing),
           field=float(H), depth=DEPTH, records=records, ratio_upper=float(ratio), threshold_lower=float(thr),
           margin=float(thr - ratio), secant_upper=math.log(float(ratio)) / float(S0), jump_gap=str(1 - 2 * BETA * U * U),
           success=bool(ok), secs=round(time.time() - t0),
           program_sha256=hashlib.sha256(open(__file__, 'rb').read()).hexdigest())
open(spec_path.replace('.json', '') + '.cert.json', 'w').write(json.dumps(res, indent=1))
print(json.dumps({k2: res[k2] for k2 in ('success', 'margin', 'secant_upper', 'jump_gap', 'secs')}), flush=True)
