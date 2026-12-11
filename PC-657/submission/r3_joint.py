"""Exact 2x6 dual expectation by conditioning on the even sublattice.

The patch and score are the R2 discovery, transcribed below. No R2 computation
or receipt is needed. One even-site word represents many legal block fillings.
"""
from fractions import Fraction
from itertools import product
from math import prod

PATCH = (  # x=-7..7, rows y=-3..3
    "..34213120402..", ".012341.043210.", "424321324041342", "2.32132032031.0",
    "321321342032034", ".304321.024032.", "..13213140230..")
UNARY = (  # x=-6..6, rows y=-2..2; a hex mask per site
    ".. 10 01 1a 01 .. 01 1a 1c 02 0c 02 ..",
    "0c 01 1a 01 .. 01 02 1d 02 1d 02 11 02",
    "01 1e 01 1a 01 02 .. 1e 1c 02 1d 02 1c",
    "06 09 1e 01 1a 01 02 1d .. 1d 02 14 02",
    ".. 14 05 1a 01 16 01 0a 1c .. 15 02 ..")
PAIR = (
    ((-2, -1), (-1, -2), ("01111", "12212", "12111", "12111", "12111")),
    ((2, 1), (3, 2), ("01100", "12111", "11111", "11110", "01100")))
O = (0, 0)
ALL = 31
COLORS = range(5)


def adjacent(v):
    x, y = v
    return ((x-1, y), (x+1, y), (x, y-1), (x, y+1))


def boundary(cells):
    return {v for x in cells for v in adjacent(x)} - cells


def proper(pins):
    return all(c in COLORS and all(pins.get(q) != c for q in adjacent(v))
               for v, c in pins.items())


def data():
    assert all(len(row) == 15 for row in PATCH)
    assert all(len(row.split()) == 13 for row in UNARY)
    patch = {(x, y): int(c) for y, row in enumerate(PATCH, -3)
             for x, c in enumerate(row, -7) if c != "."}
    unary = {(x, y): int(c, 16) for y, row in enumerate(UNARY, -2)
             for x, c in enumerate(row.split(), -6) if c != ".."}
    pairs = [(a, b, [list(map(int, row)) for row in rows]) for a, b, rows in PAIR]
    assert len(patch) == 89 and O in patch and patch[O] == 0
    assert set(adjacent(O)) <= patch.keys()
    assert proper(patch) and proper(patch | {O: 1})
    assert len(unary) == 56 and O not in unary and all(0 <= m <= ALL for m in unary.values())
    used = set(unary) | {O}
    for p, q, table in pairs:
        assert p != q and {p, q}.isdisjoint(used)
        used.update((p, q))
        assert len(table) == 5 and all(len(row) == 5 for row in table)
        assert all(max(row)-min(row) <= 1 for row in [*table, *zip(*table)])
    return patch, unary, pairs


def allowed(outside, neighbors):
    choices = ALL
    for v in neighbors:
        if v in outside:
            choices &= ~(1 << outside[v])
    return choices


def score(cells, exterior, unary, pairs):
    """Counts and integer sum of all non-origin terms touching the block."""
    even = sorted(v for v in cells if sum(v) % 2 == 0)
    odd = sorted(cells-set(even))
    assert len(even) == len(odd) == 6
    base = {v: allowed(exterior, (w for w in adjacent(v) if w not in cells)) for v in cells}
    even_lists = [[c for c in COLORS if (1 << c) & base[v]] for v in even]
    odd_neighbors = {v: [i for i, u in enumerate(even) if u in adjacent(v)] for v in odd}
    unary_terms = [(v, unary[v]) for v in cells & unary.keys()]
    pair_terms = []
    for p, q, table in pairs:
        if p in cells or q in cells:
            # Distinct odd vertices have independent, uniform allowed lists
            # conditional on the even colors. A frozen coordinate has a singleton list.
            assert sum(p) % 2 == sum(q) % 2 == 1
            table_sum = [[sum(table[a][b] for a in COLORS if (1 << a) & mask_p
                              for b in COLORS if (1 << b) & mask_q)
                          for mask_q in range(32)] for mask_p in range(32)]
            pair_terms.append((p, q, table_sum))
    z = numerator = 0
    for word in product(*even_lists):
        lists = {v: 1 << c for v, c in zip(even, word)}
        for v in odd:
            choices = base[v]
            for i in odd_neighbors[v]:
                choices &= ~(1 << word[i])
            lists[v] = choices
        mult = prod(lists[v].bit_count() for v in odd)
        if not mult:
            continue
        z += mult
        for v, selected in unary_terms:
            options = lists[v]
            numerator += (mult // options.bit_count()) * (options & selected).bit_count()
        for p, q, sums in pair_terms:
            mp = lists[p] if p in cells else 1 << exterior[p]
            mq = lists[q] if q in cells else 1 << exterior[q]
            divisor = mp.bit_count() * mq.bit_count()
            assert mult % divisor == 0
            numerator += (mult // divisor) * sums[mp][mq]
    assert z > 0
    return z, numerator


def solve():
    patch, unary, pairs = data()
    square = set(product(range(-15, 16), repeat=2))
    assert patch.keys() <= square
    initial = patch.copy()
    for v in sorted((square | boundary(square)) - patch.keys()):
        initial[v] = next(c for c in COLORS if all(initial.get(w) != c for w in adjacent(v)))
    flipped = initial | {O: 1}
    assert proper(initial) and proper(flipped)
    # Obtain all anchors from actual intersections rather than an assumed count.
    shape = list(product(range(6), range(2)))
    anchors = {(x-i, y-j) for x, y in square for i, j in shape}
    cover = neutral = 0
    rows = []
    total = Fraction()
    pair_cases = [0, 0, 0]
    for x, y in sorted(anchors):
        cells = square & {(x+i, y+j) for i, j in shape}
        rim = boundary(cells)
        if O in cells:
            assert O not in rim
            cover += 1
        elif O not in rim:
            neutral += 1
        else:
            assert len(cells) == 12 and rim <= patch.keys()
            for p, q, _ in pairs:
                pair_cases[(p in cells)+(q in cells)] += 1
            z0, s0 = score(cells, initial, unary, pairs)
            z1, s1 = score(cells, flipped, unary, pairs)
            rows.append([x, y, z0, s0, z1, s1])
            total += Fraction(s0, z0) - Fraction(s1, z1)
    n = len(anchors)
    assert (n, cover, len(rows), neutral) == (1152, 12, 16, 1124)
    # The origin indicator survives exactly the n-cover translates. For the
    # other terms only the sixteen rows contribute, whatever joint coupling is chosen.
    dual = (n - cover + total) / n
    threshold = 1 + Fraction(1, 720000)
    assert dual > threshold and total > 12 + Fraction(1, 625)
    return {"anchors": n, "contain_origin": cover, "unaffected_rim": neutral, "rim_sees_origin": len(rows),
            "pair_intersections_zero_one_two": pair_cases, "columns": ["x", "y", "Z0", "sum0", "Z1", "sum1"],
            "blocks": rows, "fillings_represented": sum(r[2]+r[4] for r in rows),
            "J": str(total), "dual_lower_bound": str(dual), "excess_above_threshold": str(dual-threshold)}


if __name__ == "__main__":
    import json
    if not __debug__:
        raise SystemExit("Assertions are required.")
    print(json.dumps(solve(), indent=2))
