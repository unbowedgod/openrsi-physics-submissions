"""Solve all four-site Hamming transport problems afresh. Standard library only."""
from collections import Counter
from fractions import Fraction
from heapq import heappop, heappush
from itertools import permutations, product
from math import lcm

COLORS = range(5)
# Clockwise from upper left. Legal interiors form a four-cycle.
STATES = [s for s in product(COLORS, repeat=4)
          if all(s[i] != s[(i+1) % 4] for i in range(4))]


def dist(x, y):
    return sum(a != b for a, b in zip(x, y))


def restrictions(tail):
    top1, bot0, bot1, left0, left1, right0, right1 = tail
    def mask(a, b):
        return (1 << a) | (1 << b)
    return left0, mask(top1, right0), mask(bot1, right1), mask(bot0, left1)


def supports(key):
    other, east, diagonal, south = key
    def one(pin):
        bans = ((1 << pin) | (1 << other), east, diagonal, south)
        return [s for s in STATES if all(((1 << c) & forbidden) == 0
                                          for c, forbidden in zip(s, bans))]
    return one(0), one(1)


def optimum(before, after):
    """Integer successive shortest paths. Check a primal flow and a Lipschitz dual."""
    unit = lcm(len(before), len(after))
    imbalance = Counter({s: unit // len(before) for s in before})
    imbalance.subtract({s: unit // len(after) for s in after})
    supply = [s for s in imbalance if imbalance[s] > 0]
    demand = [s for s in imbalance if imbalance[s] < 0]
    if not supply:
        assert not demand
        return Fraction()
    m = len(supply)
    source = m + len(demand)
    sink = source + 1
    graph = [[] for _ in range(sink+1)]

    def add(u, v, capacity, cost):
        forward = [v, capacity, cost, len(graph[v])]
        backward = [u, 0, -cost, len(graph[u])]
        graph[u].append(forward)
        graph[v].append(backward)
        return backward  # Its residual capacity is the net forward flow.

    for i, s in enumerate(supply):
        add(source, i, imbalance[s], 0)
    for j, d in enumerate(demand):
        add(m+j, sink, -imbalance[d], 0)
    flows = [[add(i, m+j, unit+1, dist(s, d)) for j, d in enumerate(demand)]
             for i, s in enumerate(supply)]
    potential = [0] * len(graph)
    left = sum(imbalance[s] for s in supply)
    while left:
        infinity = 10**12
        label = [infinity] * len(graph)
        parent = [None] * len(graph)
        label[source] = 0
        queue = [(0, source)]
        while queue:
            length, u = heappop(queue)
            if length != label[u]:
                continue
            for edge in graph[u]:
                v, cap, cost, _ = edge
                if cap:
                    reduced = cost + potential[u] - potential[v]
                    assert reduced >= 0
                    candidate = length + reduced
                    if candidate < label[v]:
                        label[v] = candidate
                        parent[v] = (u, edge)
                        heappush(queue, (candidate, v))
        assert label[sink] < infinity
        potential = [p + min(a, label[sink]) for p, a in zip(potential, label)]
        path = []
        v = sink
        while v != source:
            u, edge = parent[v]
            path.append(edge)
            v = u
        amount = min(edge[1] for edge in path)
        assert 0 < amount <= left
        for edge in path:
            v, _, _, back = edge
            edge[1] -= amount
            graph[v][back][1] += amount
        left -= amount

    # Independent optimality check on the *original* laws. The common diagonal
    # mass cancels exactly. The minimum of Hamming cones is 1-Lipschitz everywhere.
    shipped = [[edge[1] for edge in row] for row in flows]
    assert all(v >= 0 for row in shipped for v in row)
    assert list(map(sum, shipped)) == [imbalance[s] for s in supply]
    assert list(map(sum, zip(*shipped))) == [-imbalance[d] for d in demand]
    cost = sum(v * dist(s, d) for s, row in zip(supply, shipped)
               for d, v in zip(demand, row))
    dual = {z: min(potential[i]+dist(s, z) for i, s in enumerate(supply))
            for z in imbalance}
    assert cost == -sum(imbalance[z]*dual[z] for z in imbalance)
    return Fraction(cost, unit)


def solve():
    raw, proper = Counter(), Counter()
    for tail in product(COLORS, repeat=7):
        key = restrictions(tail)
        raw[key] += 1
        t, b0, b1, l0, l1, r0, r1 = tail
        if t not in (0, 1) and b0 != b1 and l0 != l1 and r0 != r1:
            proper[key] += 1
    maps = []
    for first in ((0, 1), (1, 0)):
        for rest in permutations((2, 3, 4)):
            perm = first + rest
            masks = [sum(1 << perm[i] for i in COLORS if (bits >> i) & 1)
                     for bits in range(32)]
            maps.append((perm, masks))
    unseen = set(raw)
    all_costs, proper_costs = Counter(), Counter()
    cases = proper_cases = 0
    while unseen:
        key = min(unseen)
        other, east, diagonal, south = key
        orbit = set()
        for perm, masks in maps:
            a, b, c = masks[east], masks[diagonal], masks[south]
            orbit.add((perm[other], a, b, c))
            orbit.add((perm[other], c, b, a))
        assert orbit <= unseen
        unseen.difference_update(orbit)
        before, after = supports(key)
        value = optimum(before, after)
        all_costs[value] += sum(raw[k] for k in orbit)
        count = sum(proper[k] for k in orbit)
        if count:
            proper_costs[value] += count
            proper_cases += 1
        cases += 1
    maximum = max(all_costs)
    assert (sum(all_costs.values()), sum(proper_costs.values())) == (78125, 24000)
    assert maximum == max(proper_costs) == Fraction(13, 16)
    assert (cases, proper_cases) == (989, 757)
    # Literal proper rim 02|24|20|13, clockwise marginals.
    x, y = supports(restrictions((2, 2, 4, 2, 0, 1, 3)))
    site_tv = [sum(abs(Fraction(sum(s[i] == c for s in x), len(x))
                       - Fraction(sum(s[i] == c for s in y), len(y)))
                   for c in COLORS)/2 for i in range(4)]
    assert (len(x), len(y), sum(site_tv)) == (32, 32, maximum)
    return {"normalized_rims": sum(all_costs.values()), "proper_pairs": sum(proper_costs.values()),
            "distinct_local_restrictions": len(raw), "transport_problems": cases,
            "proper_orbits": proper_cases, "maximum": str(maximum),
            "maximizing_raw_pairs": all_costs[maximum], "maximizing_proper_pairs": proper_costs[maximum],
            "witness_supports": [len(x), len(y)], "witness_clockwise_site_TV": list(map(str, site_tv))}


if __name__ == "__main__":
    import json
    if not __debug__:
        raise SystemExit("Assertions are required.")
    print(json.dumps(solve(), indent=2))
