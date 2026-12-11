"""Exact strip, boundary-window and geometric-series checks. Pure Python."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

COLORS = range(5)
RHO = F(5, 9)


def cross_ratios():
    # An entry is the intersection size of two subsets of vertical fillings.
    # In each horizontal word 5 means no pin. Fixed holes are ordinary colors.
    result = {}
    for h in (1, 2, 3):
        horizontal = list(product(range(6 if h <= 2 else 5), repeat=h))
        vertical = [(0, 0), (0, 1), (0, 5), (5, 5)] if h <= 2 else [(0, 0), (0, 1)]
        for top, bottom in vertical:
            mids = [s for s in product(COLORS, repeat=h)
                    if all(a != b for a, b in zip(s, s[1:]))
                    and s[0] != top and s[-1] != bottom]
            sets = [sum(1 << i for i, s in enumerate(mids) if all(a != b for a, b in zip(w, s)))
                    for w in horizontal]
            rows = [[(a & b).bit_count() for b in sets] for a in sets]
            assert all(min(row) > 0 for row in rows)
            maximum = F(1)
            for u, v in combinations(rows, 2):
                lo, hi = 0, 0
                for k in range(1, len(v)):
                    if u[k]*v[lo] < u[lo]*v[k]:
                        lo = k
                    if u[k]*v[hi] > u[hi]*v[k]:
                        hi = k
                maximum = max(maximum, F(u[hi]*v[lo], u[lo]*v[hi]))
            result[f"h{h} caps {top},{bottom}"] = str(maximum)
            if (h, top, bottom) == (2, 0, 0):
                ids = [horizontal.index(w) for w in [(1, 2), (2, 1)]]
                sharp = [[rows[i][j] for j in ids] for i in ids]
                assert sharp == [[7, 2], [2, 7]] and F(7-2, 7+2) == RHO
    assert max(F(v) for k, v in result.items() if k.startswith("h1")) == 4
    assert [F(v) for k, v in result.items() if k.startswith("h2")] == [
        F(49, 4), F(49, 4), F(25, 4), F(169, 36)]
    assert [F(v) for k, v in result.items() if k.startswith("h3")] == [21, 25]
    return result


def neighbors(v):
    x, y = v
    return ((x-1, y), (x+1, y), (x, y-1), (x, y+1))


def boundary(sites):
    return {p for v in sites for p in neighbors(v)} - sites


def clipped_laws():
    # Compare graph enumeration of a four-column volume to the skeleton, bridge
    # and terminal laws, including arbitrary active masks and two kinds of pins.
    sites = list(product(range(4), range(2)))
    fixtures = fillings = endpoints = 0
    def compatible(s, t):
        return all(a < 0 or b < 0 or a != b for a, b in zip(s, t))
    for code in range(256):
        active = {v for i, v in enumerate(sites) if (code >> i) & 1}
        ordered = [v for v in sites if v in active]
        for monochrome in (False, True):
            pins = {v: 3 if monochrome else (3*v[0]+v[1]) % 5 for v in boundary(active)}
            known = pins.copy()
            joint, bridges, terminals = Counter(), Counter(), Counter()
            def enumerate_all(i):
                if i == len(ordered):
                    a, u, b, v = [tuple(known[x, y] if (x, y) in active else -1 for y in range(2))
                                  for x in range(4)]
                    joint[a, b] += 1
                    bridges[a, b, u] += 1
                    terminals[a, b, v] += 1
                    return
                p = ordered[i]
                forbidden = {known.get(q) for q in neighbors(p)}
                for color in COLORS:
                    if color not in forbidden:
                        known[p] = color
                        enumerate_all(i+1)
                known.pop(p, None)
            enumerate_all(0)
            states = []
            for x in range(4):
                alphabets = [COLORS if (x, y) in active else [-1] for y in range(2)]
                states.append([s for s in product(*alphabets)
                               if (s[0] < 0 or s[0] != s[1])
                               and all(s[y] != pins.get(q) for y in range(2) if s[y] >= 0
                                       for q in neighbors((x, y)))])
            for a, b in product(states[0], states[2]):
                us = [u for u in states[1] if compatible(a, u) and compatible(u, b)]
                vs = [v for v in states[3] if compatible(b, v)]
                assert len(us)*len(vs) == joint[a, b] > 0
                assert all(bridges[a, b, u] == len(vs) for u in us)
                assert all(terminals[a, b, v] == len(us) for v in vs)
                endpoints += 1
            assert len(joint) == len(states[0])*len(states[2])
            fillings += sum(joint.values())
            fixtures += 1
    return {"four_column_fixtures": fixtures, "endpoint_pairs": endpoints, "legal_fillings": fillings}


def seam_fixture():
    # Both pre/post mixed top rows have one improper edge; the lemma permits
    # precisely the directional seam. Compare the entire 3-column window.
    n, k, r = 11, 5, 1
    old = [(i+1) % 2 for i in range(n)]
    new = [1-c for c in old]
    bottom = [2+(i % 2) for i in range(n)]
    costs, sizes = [], []
    for step in (k, k+1):
        top = new[:step]+old[step:]
        assert sum(a == b for a, b in zip(top, top[1:])) == 1
        columns = [[(a, b) for a in COLORS for b in COLORS if a != b and a != top[i] and b != bottom[i]]
                   for i in range(n)]
        def adj(a, b):
            return a[0] != b[0] and a[1] != b[1]
        def message(seq, end):
            weight = {s: int(end is None or adj(end, s)) for s in seq[0]}
            for col in seq[1:]:
                weight = {s: sum(v for t, v in weight.items() if adj(s, t)) for s in col}
            return weight
        def window(left, right):
            lower, upper = k-r, k+r
            l = message(columns[:lower+1], left)
            h = message(list(reversed(columns[upper:])), right)
            raw = {w: l[w[0]]*h[w[-1]] for w in product(*columns[lower:upper+1])
                   if all(adj(u, v) for u, v in zip(w, w[1:]))}
            z = sum(raw.values())
            assert z == sum(message(columns, left)[s] for s in columns[-1] if right is None or adj(s, right))
            return z, {w: F(c, z) for w, c in raw.items()}
        scenarios = [window((2, 4), (4, 0)), window(None, (4, 0)), window(None, None)]
        sizes.append([z for z, _ in scenarios])
        laws = [v for _, v in scenarios]
        tv = [sum(abs(laws[a][x]-laws[b][x]) for x in laws[a])/2 for a, b in ((0, 1), (1, 2), (0, 2))]
        g = min(k, n-1-k)-r
        assert max(tv[:2]) <= RHO**(g//2) and tv[2] <= sum(tv[:2])
        costs.append(list(map(str, tv)))
    return {"columns": n, "radius": r, "guard": g, "Z_fixed_mixed_free": sizes,
            "TV_left_right_both_by_wall": costs}


def surface():
    c, beta, tilt = F(999970, 10**6), F(7, 8), F(1000001, 10**6)
    tail_cost = 2 * (1 + 2*RHO/(1-RHO))
    coarse = 2 + 2*tail_cost
    assert (tail_cost, coarse, tail_cost/(tail_cost+1)) == (7, 16, beta)
    # T is an antiderivative for the geometric majorant in the end-distance sum.
    def T(m):
        return (36*m+189)*RHO**m + 56*c*beta**(m-1)
    for m in range(4, 36):
        assert T(m)-T(m+1) == (16*m+64)*RHO**m + 7*c*beta**(m-1)
    end = 12*(coarse-c) + 3*T(4)
    area = 2*2**25
    S = c*area + 4*400 + 4*coarse
    assert end == F(120592841777, 311040000) < 400
    assert S == F(209714108544, 3125)
    assert area-S == F(1091456, 3125)
    assert area-tilt*S == F(13777217054, 48828125) > 0
    return {"B": str(tail_cost), "K_coarse": str(coarse), "one_end_wall_excess": str(end),
            "L": 2**25, "A": area, "S_ceiling": str(S), "unweighted_margin_at_least": str(area-S),
            "weighted_margin_at_least": str(area-tilt*S)}


def solve():
    return {"cross_ratios": cross_ratios(), "clipped_conditional_counts": clipped_laws(),
            "fixed_free_seams": seam_fixture(), "surface": surface()}


if __name__ == "__main__":
    import json
    if not __debug__:
        raise SystemExit("Assertions are required.")
    print(json.dumps(solve(), indent=2))
