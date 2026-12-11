"""Exact checker for the two-cell kagome/martini two-terminal substitution certificate (PC-842).

    python check_exact.py certificate.json        # Python 3.9+, numpy; all arithmetic on exact integers

For every row of the certificate it
  1. enumerates the 2^18 bond configurations of the 6-tip kagome and martini cells
     (Wierman-Yu-Huang 2015, fig. 3: tips 0..5, ring 6..11, triangle i = (tip i, ring i-1, ring i);
     even triangles kept in martini with prob t, odd triangles -> 3-stars with arm prob s),
  2. glues `cells` (1 or 2) cells into a block (2 cells share tip 0 of cell A = tip 3 of cell B),
     giving the exact law of the partition induced on the exposed terminals,
  3. checks the martini critical polynomial F(s,t) has the sign the side requires,
  4. for every exterior partition eta of the exposed terminals ("all" = every set partition,
     "noncrossing" = planar ones only) and every pair of distinct eta-blocks (A, B), computes exactly
         R_K - R_M = P_kagome(A ~ B in eta v pi) - P_martini(A ~ B in eta v pi)
     (sign flipped for side = lower), and reports the minimum and whether it is > 0.
Each row states the expected verdict; the script exits non-zero if any row disagrees.
"""
import json
import sys
from fractions import Fraction
from itertools import combinations, product
from math import lcm

import numpy as np


def canon(labels):
    m, out = {}, []
    for x in labels:
        m.setdefault(x, len(m))
        out.append(m[x])
    return tuple(out)


def cell_hist(kind):
    """partition of tips (canonical) -> {(open kept-triangle bonds, open other bonds): count}."""
    tri, other = [], []
    for i in range(6):
        tip, l, r = i, 6 + (i - 1) % 6, 6 + i
        if i % 2 == 0:
            tri += [(tip, l), (l, r), (r, tip)]
        elif kind == "kagome":
            other += [(tip, l), (l, r), (r, tip)]
        else:
            c = 12 + i // 2
            other += [(c, tip), (c, l), (c, r)]
    edges = tri + other
    hist = {}
    for mask in range(1 << 18):
        par = list(range(15))

        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        a = b = 0
        for k in range(18):
            if mask >> k & 1:
                u, v = edges[k]
                ru, rv = f(u), f(v)
                if ru != rv:
                    par[ru] = rv
                if k < 9:
                    a += 1
                else:
                    b += 1
        key = canon([f(i) for i in range(6)])
        h = hist.setdefault(key, {})
        h[(a, b)] = h.get((a, b), 0) + 1
    assert sum(sum(h.values()) for h in hist.values()) == 1 << 18
    return hist


BLOCKS = {
    1: ([[0, 1, 2, 3, 4, 5]], [0, 1, 2, 3, 4, 5]),
    # cell B = cell A translated towards A's tip 0; A.tip0 = B.tip3 (internal). Exposed terminals in
    # cyclic boundary order: A.tips 1..5, then B.tips 4,5,0,1,2.
    2: ([[0, 1, 2, 3, 4, 5], [6, 7, 8, 0, 9, 10]], [1, 2, 3, 4, 5, 9, 10, 6, 7, 8]),
}


def block_index(parts, n):
    cells, exposed = BLOCKS[n]
    nodes = sorted({g for c in cells for g in c})
    pos = {g: k for k, g in enumerate(nodes)}
    sup, idx = {}, []
    for combo in product(range(len(parts)), repeat=n):
        par = list(range(len(nodes)))

        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for ci, c in zip(combo, cells):
            first = {}
            for tip, lb in enumerate(parts[ci]):
                g = pos[c[tip]]
                if lb in first:
                    ra, rb = f(first[lb]), f(g)
                    if ra != rb:
                        par[ra] = rb
                else:
                    first[lb] = g
        key = canon([f(pos[g]) for g in exposed])
        idx.append(sup.setdefault(key, len(sup)))
    support = sorted(sup, key=sup.get)
    return idx, support, len(exposed)


def law_ints(hist, parts, x_tri, x_other):
    an, ad = x_tri.numerator, x_tri.denominator
    bn, bd = x_other.numerator, x_other.denominator
    num = []
    for p in parts:
        num.append(sum(c * an**i * (ad - an)**(9 - i) * bn**j * (bd - bn)**(9 - j)
                       for (i, j), c in hist[p].items()))
    den = ad**9 * bd**9
    assert sum(num) == den
    return num, den


def martini_F(s, t):
    return 2*s**3*t**3 - 3*s**3*t**2 - 3*s**2*t**3 + 3*s**2*t**2 + 3*s**2*t - 1


def set_partitions(n):
    def rec(lab, k):
        if len(lab) == n:
            yield tuple(lab)
            return
        for x in range(k + 1):
            yield from rec(lab + [x], max(k, x + 1))
    yield from rec([], 0)


def is_noncrossing(eta):
    n = len(eta)
    return not any(eta[a] == eta[c] != eta[b] == eta[d]
                   for a, b, c, d in combinations(range(n), 4))


def check_row(row, hk, hm, parts, cache):
    n, side = row["cells"], row["side"]
    p, s, t = Fraction(row["p"]), Fraction(row["s"]), Fraction(row["t"])
    sgn = 1 if side == "upper" else -1
    F = martini_F(s, t)
    if n not in cache:
        cache[n] = block_index(parts, n)
    idx, support, nterm = cache[n]
    S = len(support)
    kn, kd = law_ints(hk, parts, p, p)
    mn, md = law_ints(hm, parts, t, s)
    kb, mb = [0] * S, [0] * S
    for combo, beta in zip(product(range(len(parts)), repeat=n), idx):
        wk = wm = 1
        for i in combo:
            wk *= kn[i]
            wm *= mn[i]
        kb[beta] += wk
        mb[beta] += wm
    KD, MD = kd**n, md**n
    assert sum(kb) == KD and sum(mb) == MD
    den = lcm(KD, MD)
    d = np.array([sgn * (kb[i] * (den // KD) - mb[i] * (den // MD)) for i in range(S)], dtype=object)
    sup = np.array(support, dtype=np.int16)
    best, arg, nev, neta = None, None, 0, 0
    for eta in set_partitions(nterm):
        if row["exterior"] == "noncrossing" and not is_noncrossing(eta):
            continue
        neta += 1
        k = max(eta) + 1
        if k == 1:
            continue
        L = sup.copy()
        first = {}
        for i, lb in enumerate(eta):
            if lb in first:
                a, b = L[:, first[lb]].copy(), L[:, i].copy()
                L = np.where(L == b[:, None], a[:, None], L)
            else:
                first[lb] = i
        reps = [eta.index(c) for c in range(k)]
        pairs = list(combinations(range(k), 2))
        key = np.zeros(S, dtype=np.int64)
        for bit, (a, b) in enumerate(pairs):
            key |= (L[:, reps[a]] == L[:, reps[b]]).astype(np.int64) << bit
        uk, inv = np.unique(key, return_inverse=True)
        order = np.argsort(inv, kind="stable")
        starts = np.searchsorted(inv[order], np.arange(len(uk)))
        gs = np.add.reduceat(d[order], starts)
        for bit, (a, b) in enumerate(pairs):
            m = sum(g for g, kk in zip(gs, uk) if (int(kk) >> bit) & 1)
            nev += 1
            if best is None or m < best:
                best, arg = m, (list(eta), reps[a], reps[b])
    margin = Fraction(best, den)
    valid = bool(sgn * F > 0 and margin > 0)
    return {"name": row["name"], "cells": n, "side": side, "p": str(p), "s": str(s), "t": str(t),
            "martini_F": float(F), "martini_F_sign_ok": bool(sgn * F > 0), "exterior": row["exterior"],
            "exterior_partitions": neta, "events": nev, "support": S,
            "min_margin": float(margin), "min_margin_exact": str(margin),
            "binding_eta_and_marked_terminals": arg, "valid": valid, "expected": row["expected_valid"],
            "agrees": valid == row["expected_valid"]}


def main():
    cert = json.load(open(sys.argv[1]))
    hk, hm = cell_hist("kagome"), cell_hist("martini")
    parts = sorted(hk)
    assert len(parts) == 129 and set(hm) == set(parts)
    cache, ok = {}, True
    for row in cert["rows"]:
        r = check_row(row, hk, hm, parts, cache)
        print(json.dumps(r), flush=True)
        ok &= r["agrees"]
    print(json.dumps({"all_rows_as_expected": ok}))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
