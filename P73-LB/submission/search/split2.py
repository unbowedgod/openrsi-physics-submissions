# Portions adapted from D. Titov, physics-commons-research (github.com/DTitovAI/physics-commons-research,
# commit 5bd8ae1, problem-73-rydberg/rebuild.py), Apache License 2.0 (LICENSE-APACHE-2.0.txt).
# Modified for this work: see NOTICE.
"""Zhao-style cumulative-exposure split with V_j(xi, x) polynomial in the cell coordinate xi in [0,1].
Index 16 = xi (real). Per cell j (width W_j):
   drift:  c - L_x V_j - (c/W_j) d_xi V_j = s0(xi,x,u) + xi(1-xi) s1(xi,x,u)        (mod sphere, |u|=1)
   cont.:  V_j(1,x) = V_{j+1}(0,x)
   term.:  V_j(xi, e) + n = t0(xi) + xi(1-xi) t1(xi)
   bound:  min(U, -n - V_1(0, x0)).
"""
import itertools
from collections import defaultdict
from functools import lru_cache
from math import sqrt
import numpy as np, scipy.sparse as sp

XI = 16
COST = {2: {(2, 3): 0.5, (6, 7): 0.25}, 3: {(2, 3): 3 / 8, (6, 7): 3 / 8, (10, 11): 1 / 8}}

def star(m): return tuple(sorted(i ^ 1 if i < 16 else i for i in m))
def canon(m): return min(m, star(m))
def isred(m): return all(i not in m or i + 1 not in m for i in (0, 4, 8, 12))
def ff(m): return sum(1 for i in m if i < 12 and i % 4 >= 2)
def keys(m):
    return (sum((1 - 2 * (i % 2)) * (1 + i // 4) for i in m if i < 12),
            sum((1 - 2 * (i % 2)) for i in m if (i < 12 and i % 4 >= 2) or 12 <= i < 14))
def xdeg(m): return sum(1 for i in m if i < 12)
def nxi(m): return m.count(XI)

@lru_cache(maxsize=None)
def red(m):
    for i in (0, 4, 8, 12):
        if i in m and i + 1 in m:
            u = list(m); u.remove(i); u.remove(i + 1)
            a = red(tuple(u))
            if i == 12:
                return a
            b = red(tuple(sorted(u + [i + 2, i + 3])))
            out = defaultdict(float)
            for t, w in a: out[t] += w
            for t, w in b: out[t] -= w
            return tuple((t, w) for t, w in out.items() if w)
    return ((canon(m), 1.0),)

def diffx(m):
    v = defaultdict(float)
    for j, i in enumerate(m):
        if i >= 12: continue
        j0 = i // 4 + 1
        k = -1 if i % 4 < 2 else 1
        u = 12 + int((i % 2 == 0) == (k < 0))
        a = tuple(sorted(m[:j] + (i ^ 2,) + m[j + 1:] + (u,)))
        for b, t in red(a):
            v[b] += t * sqrt(j0) * k / 2
    return {k: t for k, t in v.items() if t}

def xmons(d, nsec):
    for j in range(0, d + 1):
        for m in itertools.combinations_with_replacement(range(4 * nsec), j):
            if isred(m):
                yield m

def words(d, nsec, dxi=None, smin=1, xmax=None):
    """x-words (with X factor, optional drive) times xi^b ; total degree (x + xi) <= d"""
    B = defaultdict(list)
    for m in xmons(d, nsec):
        if not ff(m) or (xmax is not None and len(m) > xmax):
            continue
        for u in [(), (12,)]:
            w0 = m + u
            k = keys(w0)
            if k[1] < smin: continue
            for b in range(0, d - len(m) + 1):
                if dxi is not None and b > dxi: break
                B[k].append(tuple(sorted(w0 + (XI,) * b)))
    return [B[k] for k in sorted(B)]

def prods(B, loc=False):
    S = set()
    for b in B:
        for i, m in enumerate(b):
            a = star(m)
            for l in range(i + 1):
                base = tuple(sorted(a + b[l]))
                for extra in ([(), (XI,), (XI, XI)] if loc else [()]):
                    for t, w in red(tuple(sorted(base + extra))):
                        S.add(t)
    return S

def cmul(m, nsec):
    out = defaultdict(float)
    for pair, wt in COST[nsec].items():
        for t, w in red(tuple(sorted(m + pair))):
            out[t] += wt * w
    return out

def storages(span, nsec, dtot, pmax):
    """list of (p, m): V term xi^p * m(x), m invariant canonical x-monomial, admissible w.r.t. span"""
    out = []
    xs = [m for m in xmons(dtot, nsec) if keys(m) == (0, 0) and m == canon(m) and len(m) >= 1]
    for p in range(pmax + 1):
        for m in xs:
            if len(m) + p > dtot: continue
            ok = all(t in span or ff(t) == 1 for t in (tuple(sorted(q + (XI,) * p)) for q in diffx(m)))
            if ok and p:
                ok = all(tuple(sorted(t + (XI,) * (p - 1))) in span for t in cmul(m, nsec))
            if ok:
                out.append((p, m))
    return out

def build(nsec, knots, B0, B1, St, tdeg, log=print):
    """B0: Gram blocks for s0, B1: for s1 (localized). St: storage list (p, m) shared by all cells."""
    J = len(knots) - 1
    pos = {}; colmeas = {}
    def num(mu, t):
        k = (mu, t)
        if k not in pos:
            pos[k] = len(pos); colmeas[pos[k]] = mu
        return pos[k]
    wid = {}
    for j in range(1, J + 1):
        for s in St: wid[(j, s)] = len(wid)
    wid["n"] = len(wid)
    f = len(wid)
    rows, cols, data = [], [], []
    r = np.zeros(f); r[wid["n"]] = -1.0
    for (p, m) in St:          # -V_1(0, x0): xi^0 pure-ground terms
        if p == 0 and not ff(m): r[wid[(1, (p, m))]] -= 1.0
    cvec = {}
    dc = {m: diffx(m) for (_, m) in St}
    cc = {m: cmul(m, nsec) for (p, m) in St if p}
    xi = lambda t, p: tuple(sorted(t + (XI,) * p))
    # drift measures mu = j-1 (0-based)
    for j in range(1, J + 1):
        mu = j - 1; Wj = knots[j] - knots[j - 1]
        for pair, wt in COST[nsec].items():
            k = num(mu, pair); cvec[k] = cvec.get(k, 0.0) + wt
        for s in St:
            p, m = s; w = wid[(j, s)]
            for t, v in dc[m].items():
                rows.append(w); cols.append(num(mu, xi(t, p))); data.append(v)
            if p:
                for t, v in cc[m].items():
                    rows.append(w); cols.append(num(mu, xi(t, p - 1))); data.append(v * p / Wj)
    # terminal measures: moments xi^k, mu = 2J-1+j-1 ; identity 0 - P = t0 + xi(1-xi) t1 with P = -(V_j(xi,e)+n)
    for j in range(1, J + 1):
        mu = 2 * J - 1 + j - 1
        for s in St:
            p, m = s
            if ff(m): continue
            val = float((-1) ** sum(1 for i in m if 4 <= i < 8))
            rows.append(wid[(j, s)]); cols.append(num(mu, (XI,) * p)); data.append(-val)
        rows.append(wid["n"]); cols.append(num(mu, ())); data.append(-1.0)
    # Gram rows
    g0 = f; Ball = []; blockmeas = []
    def gram(mu, blocks, loc):
        nonlocal g0
        for b in blocks:
            Ball.append(b); blockmeas.append(mu)
            for i, m in enumerate(b):
                a = star(m)
                for l in range(i + 1):
                    base = tuple(sorted(a + b[l]))
                    sc = -(sqrt(2.0) if i != l else 1.0)
                    terms = [((), 1.0)] if not loc else [((XI,), 1.0), ((XI, XI), -1.0)]
                    for extra, e in terms:
                        for t, w in red(tuple(sorted(base + extra))):
                            rows.append(g0); cols.append(num(mu, t)); data.append(sc * w * e)
                    g0 += 1
    for j in range(1, J + 1):
        gram(j - 1, B0, False); gram(j - 1, B1, True)
    tb0 = [[(XI,) * k for k in range(tdeg + 1)]]
    tb1 = [[(XI,) * k for k in range(tdeg)]] if tdeg >= 1 else []
    for j in range(1, J + 1):
        mu = 2 * J - 1 + j - 1
        gram(mu, tb0, False); gram(mu, tb1, True)
    n = len(pos)
    c = np.zeros(n)
    for k, v in cvec.items(): c[k] = v
    A = sp.csc_matrix((data, (rows, cols)), shape=(g0, n)); A.sum_duplicates(); A.eliminate_zeros()
    # continuity V_{j+1}(0,x) = V_j(1,x) by substitution: full w = T wred
    Sset = set(St)
    for (p, m) in St:
        assert (0, m) in Sset, ("storage with p>0 lacks p=0 partner", p, m)
    red_ids = {}
    Trows, Tcols, Tdat = [], [], []
    expr = {}   # full var -> dict(red var -> coef)
    for j in range(1, J + 1):
        for s_ in St:
            p, m = s_
            if j > 1 and p == 0:
                e = defaultdict(float)
                for (q, mm) in St:
                    if mm == m:
                        for kk, vv in expr[(j - 1, (q, mm))].items(): e[kk] += vv
                expr[(j, s_)] = dict(e)
            else:
                red_ids[(j, s_)] = len(red_ids)
                expr[(j, s_)] = {red_ids[(j, s_)]: 1.0}
    red_ids["n"] = len(red_ids); expr["n"] = {red_ids["n"]: 1.0}
    fr = len(red_ids)
    for key, e in expr.items():
        for kk, vv in e.items():
            Trows.append(wid[key]); Tcols.append(kk); Tdat.append(vv)
    T = sp.csr_matrix((Tdat, (Trows, Tcols)), shape=(f, fr))
    A = A.tocsr()
    A = sp.vstack([(T.T @ A[:f]), A[f:]]).tocsc()
    r = T.T @ r
    g0 = g0 - f + fr; f_full = f; f = fr
    # reorder columns by measure; blocks already ordered? sort blocks by measure (stable)
    order = sorted(range(n), key=lambda k: (colmeas[k], k))
    A = A[:, order]; c = c[order]
    cm = [colmeas[k] for k in order]
    # reorder Gram rows by block measure
    t = np.r_[0, np.cumsum([len(b) * (len(b) + 1) // 2 for b in Ball])]
    bord = sorted(range(len(Ball)), key=lambda q: (blockmeas[q], q))
    rowperm = list(range(f)) + [f + x for q in bord for x in range(t[q], t[q + 1])]
    A = A.tocsr()[rowperm]
    Ball = [Ball[q] for q in bord]; bm = [blockmeas[q] for q in bord]
    # measures with no columns must not exist: relabel measures densely
    used = sorted(set(cm) | set(bm)); rel = {u: i for i, u in enumerate(used)}
    cm = [rel[x] for x in cm]; bm = [rel[x] for x in bm]
    log(f"split2: cells {J} storages {len(St)} w {f} moments {n} gram-rows {g0-f} blocks {len(Ball)}")
    inv = np.empty(n, int); inv[order] = np.arange(n)
    build.T = T; build.wid_full = wid
    return A.tocsr(), r, c, Ball, f, cm, bm, {k: int(inv[v]) for k, v in pos.items()}, red_ids
