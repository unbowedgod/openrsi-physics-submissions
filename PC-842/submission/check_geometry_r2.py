"""R2: independent re-implementation of the 2-cell two-terminal comparison.

Independent of cells.py/scan2.py/cert_check.py: the cells are built from kagome coordinates
(selected hexagons = one colour class of the hexagon centres; martini = every DOWN triangle -> star),
the block's terminal cyclic order comes from angles around the shared tip, block laws come from
explicit bond enumeration of each cell plus gluing on real vertex ids, and two-terminal connectivity
is decided by a bitmask closure (not label merging). The martini critical polynomial is re-derived
by enumerating the 6-bond generator (P(all three terminals joined) - P(none joined)).

usage: python r2_geom_check.py p s t [all]      (rationals)
"""
import sys
import math
from fractions import Fraction
from itertools import combinations
from collections import defaultdict
import numpy as np

# ---------- geometry: integer coords (X, Y) <-> (X/2, Y*sqrt3/2); unit bond <=> X^2+3Y^2 == 4
def lattice(R=6):
    sites = set()
    for i in range(-R, R + 1):
        for j in range(-R, R + 1):
            ox, oy = 4 * i + 2 * j, 2 * j
            for dx, dy in ((0, 0), (2, 0), (1, 1)):
                sites.add((ox + dx, oy + dy))
    return sites


def nbrs(v, sites):
    x, y = v
    return [(x + dx, y + dy) for dx, dy in ((2, 0), (-2, 0), (1, 1), (-1, -1), (1, -1), (-1, 1))
            if (x + dx, y + dy) in sites]


def hex_centres(R=4):
    out = []
    for i in range(-R, R + 1):
        for j in range(-R, R + 1):
            out.append(((4 * i + 2 * j + 3, 2 * j + 1), (i - j) % 3))
    return out


def cell(h, sites):
    """the 6 triangles having an edge on hexagon h. returns list of (triangle vertex triple, tip)."""
    hv = {v for v in sites if (v[0] - h[0])**2 + 3 * (v[1] - h[1])**2 == 4}
    assert len(hv) == 6
    tris = set()
    for a in hv:
        for b in nbrs(a, sites):
            if b in hv:
                for c in nbrs(a, sites):
                    if c in nbrs(b, sites) and c not in hv:
                        tris.add((frozenset((a, b, c)), c))
    assert len(tris) == 6
    return list(tris)


def is_down(tri):
    ys = sorted(v[1] for v in tri)
    return ys[0] == ys[1]  # two vertices at the top -> pointing down
    # (up triangle: two at bottom, ys[1]==ys[2])


def cell_bonds(tris, kind):
    """bonds as (u, v, group) group 0 = kagome-or-kept triangle (prob p or t), 1 = other (p or s)."""
    bonds = []
    for tri, tip in tris:
        a, b, c = sorted(tri)
        down = is_down(tri)
        if kind == "kagome" or not down:
            g = 1 if down else 0      # kagome: both groups get prob p; martini: kept up-triangle, prob t
            bonds += [(a, b, g), (b, c, g), (a, c, g)]
        else:
            ctr = ("star",) + tuple(sorted(tri))
            bonds += [(ctr, a, 1), (ctr, b, 1), (ctr, c, 1)]
    return bonds


def partition_hist(bonds, terms):
    """enumerate all bond subsets; histogram of terminal partition (frozenset of frozensets) by (#open g0, #open g1)."""
    verts = sorted({u for b in bonds for u in b[:2]}, key=repr)
    vid = {v: i for i, v in enumerate(verts)}
    E = [(vid[u], vid[v], g) for u, v, g in bonds]
    T = [vid[x] for x in terms]
    n0 = sum(1 for e in E if e[2] == 0)
    n1 = len(E) - n0
    hist = defaultdict(lambda: defaultdict(int))
    for mask in range(1 << len(E)):
        par = list(range(len(verts)))

        def f(x):
            r = x
            while par[r] != r:
                r = par[r]
            while par[x] != r:
                par[x], x = r, par[x]
            return r
        c0 = c1 = 0
        for k, (u, v, g) in enumerate(E):
            if mask >> k & 1:
                if g == 0:
                    c0 += 1
                else:
                    c1 += 1
                ru, rv = f(u), f(v)
                if ru != rv:
                    par[ru] = rv
        groups = defaultdict(set)
        for x, tv in zip(terms, T):
            groups[f(tv)].add(x)
        key = frozenset(frozenset(g) for g in groups.values())
        hist[key][(c0, c1)] += 1
    return hist, n0, n1


def evaluate(hist, n0, n1, x0, x1):
    out = {}
    for key, cnt in hist.items():
        out[key] = sum(c * x0**a * (1 - x0)**(n0 - a) * x1**b * (1 - x1)**(n1 - b) for (a, b), c in cnt.items())
    return out


def glue(l1, l2, exposed):
    out = defaultdict(Fraction)
    for k1, w1 in l1.items():
        for k2, w2 in l2.items():
            blocks = [set(b) for b in k1] + [set(b) for b in k2]
            merged = True
            while merged:
                merged = False
                for i in range(len(blocks)):
                    for j in range(i + 1, len(blocks)):
                        if blocks[i] & blocks[j]:
                            blocks[i] |= blocks.pop(j)
                            merged = True
                            break
                    if merged:
                        break
            key = frozenset(frozenset(x for x in b if x in exposed) for b in blocks)
            key = frozenset(b for b in key if b)
            out[key] += w1 * w2
    return dict(out)


def martini_F_enum(s, t):
    """generator: triangle x0x1x2 (bonds t), arms xi-ci (bonds s); terminals c0,c1,c2."""
    E = [(0, 1, t), (1, 2, t), (0, 2, t), (0, 3, s), (1, 4, s), (2, 5, s)]
    pall = pnone = Fraction(0)
    for mask in range(64):
        par = list(range(6))

        def f(x):
            while par[x] != x:
                x = par[x]
            return x
        w = Fraction(1)
        for k, (u, v, q) in enumerate(E):
            if mask >> k & 1:
                w *= q
                par[f(u)] = f(v)
            else:
                w *= 1 - q
        r = [f(3), f(4), f(5)]
        if r[0] == r[1] == r[2]:
            pall += w
        if len(set(r)) == 3:
            pnone += w
    return pall - pnone


def all_set_partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for sub in all_set_partitions(rest):
        yield [[first]] + sub
        for i in range(len(sub)):
            yield sub[:i] + [[first] + sub[i]] + sub[i + 1:]


def crossing(blocks, pos):
    for A, B in combinations(blocks, 2):
        for a1, a2 in combinations(sorted(pos[x] for x in A), 2):
            inside = [a1 < pos[b] < a2 for b in B]
            if any(inside) and not all(inside):
                return True
    return False


def main():
    p, s, t = (Fraction(x) for x in sys.argv[1:4])
    use_all = len(sys.argv) > 4 and sys.argv[4] == "all"
    # critical polynomial cross-check
    Fs = martini_F_enum(s, t)
    Fpoly = 2*s**3*t**3 - 3*s**3*t**2 - 3*s**2*t**3 + 3*s**2*t**2 + 3*s**2*t - 1
    assert Fs == Fpoly, "critical polynomial mismatch"
    assert Fs > 0, "martini not supercritical"
    sites = lattice()
    H = [h for h, col in hex_centres() if col == 0]
    h1 = (3, 1)
    assert (h1, 0) in [(h, c) for h, c in hex_centres()]
    c1 = cell(h1, sites)
    tips1 = {tip for _, tip in c1}
    # a selected neighbour sharing a tip
    for h in H:
        if h == h1:
            continue
        c2 = cell(h, sites)
        tips2 = {tip for _, tip in c2}
        if tips1 & tips2:
            break
    shared = (tips1 & tips2).pop()
    exposed = sorted((tips1 | tips2) - {shared},
                     key=lambda v: math.atan2((v[1] - shared[1]) * math.sqrt(3) / 2, (v[0] - shared[0]) / 2))
    assert len(exposed) == 10
    # parity check at the shared tip: up-triangle in one cell, down in the other
    kinds = [is_down(tri) for cc in (c1, c2) for tri, tip in cc if tip == shared]
    assert sorted(kinds) == [False, True]
    laws = {}
    for kind, x0, x1 in (("kagome", p, p), ("martini", t, s)):
        ls = []
        for cc in (c1, c2):
            hist, n0, n1 = partition_hist(cell_bonds(cc, kind), sorted({tip for _, tip in cc}))
            l = evaluate(hist, n0, n1, x0, x1)
            assert sum(l.values()) == 1
            ls.append(l)
        laws[kind] = glue(ls[0], ls[1], set(exposed))
        assert sum(laws[kind].values()) == 1
    support = sorted(set(laws["kagome"]) | set(laws["martini"]), key=lambda k: sorted(sorted(map(repr, b)) for b in k))
    print("support", len(support), flush=True)
    pos = {v: i for i, v in enumerate(exposed)}
    S = len(support)
    P = np.zeros((S, 10), dtype=np.int64)
    for r, key in enumerate(support):
        for c, b in enumerate(key):
            P[r, c] = sum(1 << pos[v] for v in b)
    dfr = [laws["kagome"].get(k, Fraction(0)) - laws["martini"].get(k, Fraction(0)) for k in support]
    den = 1
    for x in dfr:
        den = den * x.denominator // math.gcd(den, x.denominator)
    dint = np.array([x.numerator * (den // x.denominator) for x in dfr], dtype=object)
    best, arg, nev, neta = None, None, 0, 0
    for blocks in all_set_partitions(list(range(10))):
        if not use_all and crossing(blocks, {i: i for i in range(10)}):
            continue
        neta += 1
        if len(blocks) == 1:
            continue
        C = [sum(1 << i for i in b) for b in blocks]
        comps = []
        for ci in C:
            m = np.full(S, ci, dtype=np.int64)
            while True:
                hit = (P & m[:, None]) != 0
                m2 = m | np.bitwise_or.reduce(np.where(hit, P, 0), axis=1)
                for cj in C:
                    m2 = m2 | np.where((m2 & cj) != 0, cj, 0)
                if np.array_equal(m2, m):
                    break
                m = m2
            comps.append(m)
        for i, j in combinations(range(len(C)), 2):
            ev = (comps[i] & C[j]) != 0
            val = dint[ev].sum() if ev.any() else 0
            nev += 1
            if best is None or val < best:
                best, arg = val, (blocks, i, j)
    margin = Fraction(int(best), den)
    print({"p": str(p), "s": str(s), "t": str(t), "F": float(Fs), "exterior": "all" if use_all else "non-crossing",
           "exterior_partitions": neta, "events": nev, "support": S, "min_margin": float(margin),
           "binding": arg, "valid": margin > 0})
    print("min_margin_exact", margin)


if __name__ == "__main__":
    main()
