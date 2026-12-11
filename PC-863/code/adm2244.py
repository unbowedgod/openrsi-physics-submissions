"""Own symmetric adjacency-decomposition driver for L(2,2,4,4) (independent of PANDA's class logic).
Facets are stored as integer slack vectors on the 256 deterministic vertices (index fa*16+fb)."""
import sys, os, json, itertools, random, time, subprocess
from fractions import Fraction
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bellpoly import setup, rank_exact
from canon2244 import canon, GROUP_ORDER
from math import gcd
X = Y = 2; A = B = 4
coords, cidx, strat, sidx, V64 = setup(X, Y, A, B)
# Collins-Gisin coordinates (48): pA(a|x) a<3, pB(b|y) b<3, p(ab|xy) a,b<3
def cg(fa, fb):
    r = []
    for x in range(2):
        for a in range(3): r.append(int(fa[x] == a))
    for y in range(2):
        for b in range(3): r.append(int(fb[y] == b))
    for x in range(2):
        for y in range(2):
            for a in range(3):
                for b in range(3): r.append(int(fa[x] == a and fb[y] == b))
    return r
VCG = np.array([cg(fa, fb) for fa, fb in strat], dtype=np.int64)
NV, D = VCG.shape
def normalize(s):
    s = [Fraction(t) for t in s]
    den = 1
    for t in s: den = den * t.denominator // gcd(den, t.denominator)
    s = [int(t * den) for t in s]
    g = 0
    for t in s: g = gcd(g, abs(t))
    return np.array([t // g for t in s], dtype=np.int64)
VAFF = np.hstack([np.ones((NV, 1)), VCG]).astype(float)
def affine_rank_float(idx):
    return int(np.linalg.matrix_rank(VAFF[list(idx)])) - 1 if len(idx) else -1
def affine_rank(idx, exact=False):
    if exact: return rank_exact([[1] + list(map(int, VCG[i])) for i in idx]) - 1
    return affine_rank_float(idx)
def basis_rows(idx):
    """greedy subset of idx whose affine rows are a basis of span (float, then used exactly)"""
    sel = []; M = np.zeros((0, D + 1))
    for i in idx:
        M2 = np.vstack([M, VAFF[i]])
        if np.linalg.matrix_rank(M2) > M.shape[0]: sel.append(i); M = M2
        if len(sel) == D + 1: break
    return sel
def nullspace_exact(rows, n):
    """basis of {z in Q^n : rows @ z = 0}"""
    M = [[Fraction(v) for v in r] for r in rows]
    piv = []; r = 0
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]; M[r] = [v / pv for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    free = [c for c in range(n) if c not in piv]
    basis = []
    for fc in free:
        z = [Fraction(0)] * n; z[fc] = Fraction(1)
        for i, pc in enumerate(piv): z[pc] = -M[i][fc]
        basis.append(z)
    return basis
def _norm_int(v):
    g = 0
    for t in v: g = gcd(g, abs(int(t)))
    return [int(t) // g for t in v] if g else [int(t) for t in v]
def random_ridge(rng, Sface=None):
    """Random facet of the face {v: Sface[v]==0} (or of the whole polytope if Sface is None),
    returned as integer slack vector on all 256 vertices of an affine functional valid on the face's vertices."""
    W = list(range(NV)) if Sface is None else [i for i in range(NV) if Sface[i] == 0]
    target = (D - 1) if Sface is None else affine_rank(W) - 1
    c = rng.integers(-7, 8, D)
    vals = VCG @ c
    h = [int(vals[W].max())] + [int(t) for t in c]   # slack = h0 - hv.x
    while True:
        slack = h[0] - VCG @ np.array(h[1:], dtype=object)
        T = [i for i in W if slack[i] == 0]
        if affine_rank(T) == target: return np.array(_norm_int(slack), dtype=object)
        ns = nullspace_exact([[1] + list(map(int, VCG[i])) for i in basis_rows(T)], D + 1)
        while True:
            coef = [int(rng.integers(-3, 4)) for _ in ns]
            g = [sum(Fraction(cf) * b[k] for cf, b in zip(coef, ns)) for k in range(D + 1)]
            den = 1
            for t in g: den = den * t.denominator // gcd(den, t.denominator)
            g = [int(t * den) for t in g]
            gval = g[0] + VCG @ np.array(g[1:], dtype=object)
            if any(gval[i] != 0 for i in W): break
        if not any(gval[i] > 0 for i in W): g = [-t for t in g]; gval = -gval
        lam = min(Fraction(int(slack[i]), int(gval[i])) for i in W if gval[i] > 0)
        # slack_new = slack - lam*gval  => h_new0 - hv_new.x with h0' = h0 - lam*g0, hv' = hv + lam*gv
        h = [lam.denominator * h[0] - lam.numerator * g[0]] + [lam.denominator * h[k + 1] + lam.numerator * g[k + 1] for k in range(D)]
        h = _norm_int(h)
def ridges_cdd(S):
    """facets of the facet with slack S, as affine functionals on CG coords (via pycddlib exact)."""
    import cdd.gmp as cdd
    T = [i for i in range(NV) if S[i] == 0]
    rows = [[1] + list(map(int, VCG[i])) for i in T]
    mat = cdd.matrix_from_array(rows, rep_type=cdd.RepType.GENERATOR)
    poly = cdd.polyhedron_from_matrix(mat); H = cdd.copy_inequalities(poly)
    out = [list(H.array[i]) for i in range(len(H.array)) if i not in H.lin_set]
    # each row (b, a): b + a.x >= 0 ; slack on all vertices
    res = []
    for r in out:
        r = [Fraction(t) for t in r]
        res.append([r[0] + sum(r[k + 1] * int(VCG[i][k]) for k in range(D)) for i in range(NV)])
    return res, len(T)
def rotate(S, sr):
    """neighbour facet across ridge with slack sr (valid on F's vertices, tight on the ridge)."""
    mu = max(Fraction(-Fraction(sr[i])) / int(S[i]) for i in range(NV) if S[i] > 0)
    return normalize([Fraction(sr[i]) + mu * int(S[i]) for i in range(NV)])
