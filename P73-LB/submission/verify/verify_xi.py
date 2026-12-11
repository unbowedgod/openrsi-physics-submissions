"""Independent exact verifier for a cumulative-exposure split certificate with polynomial cell coordinate
(Problem 73, bit-flipped CCZ, perfect blockade, shared drive |u| <= 1).  Standard library only.

Variables: indices 0..11 = (g_k, conj g_k, X_k, conj X_k) for sector k = 1,2,3 (4(k-1)+0..3), X_k = i r_k;
12 = u, 13 = conj u, 16 = xi (real cell coordinate).  Coefficients in Q(sqrt2, sqrt3) as 8-int field elements
[a1,0,a2,0,a3,0,a6,0] meaning a1 + a2 sqrt2 + a3 sqrt3 + a6 sqrt6 (over a common denominator).
Dynamics: dX_k/dt = sqrt(k) u g_k / 2, dg_k/dt = -sqrt(k) conj(u) X_k / 2; cost c = (3|X1|^2+3|X2|^2+|X3|^2)/8.

Certificate: rational knots 0 = e_0 < ... < e_J = U; per cell j a real polynomial V_j(xi, x); rational n;
Gram blocks (real symmetric, given with a rational lower factor L for the positivity test) for
  (D_j)  c - L_u V_j - (c/W_j) dV_j/dxi  ==  v*Q0 v + xi(1-xi) w*Q1 w        mod (g gbar + X Xbar - 1, u ubar - 1)
  (T_j)  V_j(xi, e) + n                  ==  a*T0 a + xi(1-xi) b*T1 b       (e: g=(1,-1,1), X=0; words in xi only)
  (C_j)  V_j(1, x) == V_{j+1}(0, x)      (exact polynomial equality modulo the sphere relations)
  (I)    every V_j real and invariant under (g_k, X_k) -> e^{i k a} (g_k, X_k)   (constant on the CZ orbit)
Theorem: exposure >= min(U, -n - V_1(0, x0)), x0: g = (1,1,1), X = 0.
"""
import sys, json, math, hashlib
from fractions import Fraction
from collections import defaultdict

def fe(a):
    """field element -> 4 ints (real parts only); imaginary parts must vanish"""
    if isinstance(a, int):
        return (a, 0, 0, 0)
    assert isinstance(a, list) and len(a) == 8 and all(isinstance(x, int) for x in a)
    assert a[1] == a[3] == a[5] == a[7] == 0, "non-real coefficient"
    return (a[0], a[2], a[4], a[6])

def fmul_root(c, k):
    """multiply 4-vector c by sqrt(k), k in {1,2,3}"""
    if k == 1:
        return c
    a, b, d, e = c   # a + b r2 + d r3 + e r6
    if k == 2:       # *r2: a r2 + 2b + d r6 + 2e r3
        return (2 * b, a, 2 * e, d)
    if k == 3:       # *r3: a r3 + b r6 + 3d + 3e r2
        return (3 * d, 3 * e, a, b)
    raise ValueError

def isqrt_bounds(k, P):
    """rational lo, hi with lo <= sqrt(k) <= hi, error 2^-P"""
    s = math.isqrt(k << (2 * P))
    lo = Fraction(s, 1 << P)
    hi = Fraction(s + (0 if s * s == k << (2 * P) else 1), 1 << P)
    return lo, hi

def enclose(c, den, P=160):
    lo = Fraction(c[0], den); hi = Fraction(c[0], den)
    for q, k in ((1, 2), (2, 3), (3, 6)):
        if c[q] == 0: continue
        a, b = isqrt_bounds(k, P)
        x, y = Fraction(c[q], den) * a, Fraction(c[q], den) * b
        lo += min(x, y); hi += max(x, y)
    return lo, hi

from functools import lru_cache

XI = 16
COSTW = {(2, 3): Fraction(3, 8), (6, 7): Fraction(3, 8), (10, 11): Fraction(1, 8)}

def conj(m): return tuple(sorted(i ^ 1 if i < 16 else i for i in m))

@lru_cache(maxsize=None)
def normal(m):
    """normal form: u ubar -> 1, g gbar -> 1 - X Xbar (xi untouched)"""
    m = list(m)
    while 12 in m and 13 in m:
        m.remove(12); m.remove(13)
    out = {tuple(sorted(m)): 1}
    for s in range(3):
        g, gb, X, Xb = 4 * s, 4 * s + 1, 4 * s + 2, 4 * s + 3
        new = defaultdict(int)
        for mono, c in out.items():
            e = min(mono.count(g), mono.count(gb))
            if e == 0:
                new[mono] += c; continue
            rest = list(mono)
            for _ in range(e):
                rest.remove(g); rest.remove(gb)
            for j in range(e + 1):
                new[tuple(sorted(rest + [X, Xb] * j))] += c * math.comb(e, j) * (-1) ** j
        out = {k: v for k, v in new.items() if v}
    return tuple(out.items())

class Poly:
    """exact polynomial with coefficients Fraction-4-vectors (1, r2, r3, r6), kept in normal form"""
    def __init__(self): self.t = defaultdict(lambda: [Fraction(0)] * 4)
    def add(self, m, c, w):
        for mm, s in normal(tuple(sorted(m))):
            v = self.t[mm]
            for q in range(4):
                if c[q]: v[q] += c[q] * w * s
    def nonzero(self): return [m for m, v in self.t.items() if any(v)]

def deriv_x(m):
    res = []
    for j, i in enumerate(m):
        if i >= 12: continue
        k = i // 4 + 1; rest = m[:j] + m[j + 1:]; r = i % 4; b = 4 * (k - 1)
        if r == 0: res.append((rest + (b + 2, 13), k, -1))
        elif r == 1: res.append((rest + (b + 3, 12), k, -1))
        elif r == 2: res.append((rest + (b + 0, 12), k, +1))
        else: res.append((rest + (b + 1, 13), k, +1))
    return res

def poly_terms(st):
    T = {}
    den = st["den"]
    for m, a in st["terms"]:
        m = tuple(m)
        assert list(m) == sorted(m) and all(0 <= i < 12 or i == XI for i in m) and m not in T
        c = fe(a); T[m] = tuple(Fraction(x, den) for x in c)
    for m, c in T.items():
        assert T.get(conj(m)) == c, ("not real", m)
        assert sum((i // 4 + 1) * (1 if i % 2 == 0 else -1) for i in m if i < 12) == 0, ("not z-invariant", m)
    return T

def gram_add(P, grams, mult, sign=-1):
    """P += sign * mult * sum_blocks v* Q v ; returns minimum certified PD margin"""
    worst = None
    for g in grams:
        basis = [tuple(b[0]) for b in g["basis"]]
        n = len(basis); den = g["den"]; low = g["lower"]
        Lf = g["factor"]["lower"]; Ld = g["factor"]["den"]
        assert len(low) == n == len(Lf) and all(len(low[i]) == i + 1 == len(Lf[i]) for i in range(n))
        for i in range(n):
            ci = conj(basis[i])
            for j in range(i + 1):
                c = fe(low[i][j])
                if not any(c): continue
                cc = tuple(Fraction(x, den) for x in c)
                mono = tuple(sorted(ci + basis[j]))
                for extra, w in mult:
                    P.add(mono + extra, cc, sign * w)
                    if i != j: P.add(conj(mono) + extra, cc, sign * w)
        rad = [Fraction(0)] * n; diag = [None] * n
        for i in range(n):
            for j in range(i + 1):
                lo, hi = enclose(fe(low[i][j]), den)
                llt = Fraction(sum(x * y for x, y in zip(Lf[i][:j + 1], Lf[j][:j + 1])), Ld * Ld)
                if i == j: diag[i] = lo - llt
                else:
                    r = max(abs(lo - llt), abs(hi - llt)); rad[i] += r; rad[j] += r
        marg = min(diag[i] - rad[i] for i in range(n))
        assert marg > 0, ("Gram block not certified PD", float(marg))
        worst = marg if worst is None else min(worst, marg)
    return worst

def rootmul(c, k):
    return fmul_root(c, k)

def main(path):
    raw = open(path, 'rb').read(); cert = json.loads(raw)
    assert cert["kind"] == "xi_split_exposure_certificate" and cert["sectors"] == 3
    knots = [Fraction(p, q) for p, q in cert["knots"]]
    J = len(knots) - 1
    assert knots[0] == 0 and all(a < b for a, b in zip(knots, knots[1:])) and len(cert["cells"]) == J
    U = knots[-1]; nval = Fraction(*cert["n"])
    Vs = [poly_terms(cell["V"]) for cell in cert["cells"]]
    worst = None
    LOC = [((XI,), 1), ((XI, XI), -1)]
    for j, (cell, V) in enumerate(zip(cert["cells"], Vs), start=1):
        Wj = knots[j] - knots[j - 1]
        # (D_j)
        P = Poly()
        for pair, w in COSTW.items(): P.add(pair, (w, 0, 0, 0), 1)
        for m, c in V.items():
            for mm, k, sg in deriv_x(m):
                P.add(mm, rootmul(c, k), -Fraction(sg, 2))
            p = m.count(XI)
            if p:
                rest = list(m); rest.remove(XI); rest = tuple(rest)
                for pair, w in COSTW.items():
                    P.add(rest + pair, c, -Fraction(p) * w / Wj)
        w1 = gram_add(P, cell["drift0"], [((), 1)])
        w2 = gram_add(P, cell["drift1"], LOC) if cell["drift1"] else w1
        nz = P.nonzero(); assert not nz, ("drift identity fails", j, len(nz), nz[:3])
        # (T_j): polynomial in xi
        Tp = Poly()
        for m, c in V.items():
            if any(i < 12 and i % 4 >= 2 for i in m): continue
            assert c[1:] == (0, 0, 0)
            sign = (-1) ** sum(1 for i in m if 4 <= i < 8)
            Tp.add((XI,) * m.count(XI), c, sign)
        Tp.add((), (nval, 0, 0, 0), 1)
        w3 = gram_add(Tp, cell["term0"], [((), 1)])
        w4 = gram_add(Tp, cell["term1"], LOC) if cell["term1"] else w3
        nz = Tp.nonzero(); assert not nz, ("terminal identity fails", j, nz[:3])
        worst = min(x for x in (worst, w1, w2, w3, w4) if x is not None)
    # (C_j)
    for j in range(J - 1):
        Pc = Poly()
        for m, c in Vs[j].items():
            Pc.add(tuple(i for i in m if i != XI), c, 1)
        for m, c in Vs[j + 1].items():
            if XI not in m: Pc.add(m, c, -1)
        nz = Pc.nonzero(); assert not nz, ("continuity fails", j + 1, nz[:3])
    v0 = Fraction(0)
    for m, c in Vs[0].items():
        if XI in m or any(i % 4 >= 2 for i in m): continue
        assert c[1:] == (0, 0, 0); v0 += c[0]
    obj = -nval - v0
    B = Fraction(*cert["bound"])
    assert B <= obj and B <= U, ("claimed bound exceeds certified value", float(obj), float(U))
    print("sha256", hashlib.sha256(raw).hexdigest())
    print("cells", J, "knots", [str(k) for k in knots])
    print("V terms per cell", [len(v) for v in Vs], "gram blocks", sum(len(c["drift0"]) + len(c["drift1"]) for c in cert["cells"]))
    print("min certified PD margin ~ %.3e" % float(worst))
    print("drift, terminal and continuity identities: exact OK")
    print("certified value min(U, -n - V_1(0,x0)) =", min(obj, U), "~ %.12f" % float(min(obj, U)))
    print("VERDICT: certified lower bound", B, "~ %.12f" % float(B))

if __name__ == "__main__":
    main(sys.argv[1])
