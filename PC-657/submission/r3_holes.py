"""Integer checks of filling and conditioning at a mixed window boundary."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import prod

COLORS = range(5)
U = (0, 0)


def adjacent(p):
    x, y = p
    return ((x-1, y), (x+1, y), (x, y-1), (x, y+1))


def boundary(sites):
    return {v for p in sites for v in adjacent(p)} - sites


def partition(sites, pins):
    """Frontier elimination on the original clipped graph with literal pins."""
    assert not sites.intersection(pins)
    order = sorted(sites)
    previous = []
    states = {(): 1}
    for i, v in enumerate(order):
        future = set(order[i+1:])
        near = set(adjacent(v))
        available = set(COLORS) - {pins[q] for q in near & pins.keys()}
        blocked_ids = [j for j, p in enumerate(previous) if p in near]
        keep = previous + [v]
        retain = [j for j, p in enumerate(keep) if future.intersection(adjacent(p))]
        new = defaultdict(int)
        for word, mass in states.items():
            for color in available - {word[j] for j in blocked_ids}:
                extended = word + (color,)
                new[tuple(extended[j] for j in retain)] += mass
        states = new
        previous = [keep[j] for j in retain]
    return sum(states.values())


def filled_joint(omega, shell, hole):
    """Sum instead over the four odd sites; the nine even sites are then independent."""
    odd = sorted(p for p in omega if sum(p) % 2)
    even = omega - set(odd)
    assert len(odd) == 4 and len(even) == 9
    table = [[0]*5 for _ in COLORS]
    for word in product(COLORS, repeat=4):
        pins = dict(zip(odd, word)) | shell
        options = {p: set(COLORS) - {pins[q] for q in adjacent(p)} for p in even}
        count = prod(len(opts) for p, opts in options.items() if p != U)
        for color in options[U]:
            table[pins[hole]][color] += count
    return table


def shell_test():
    omega = {(x, y) for x in range(-2, 3) for y in range(-2, 3) if abs(x)+abs(y) < 3}
    hole, sample, defect = (1, 0), (3, 0), (2, 1)
    hole_color = 2
    active = (omega-{hole}) | {sample}
    shell = boundary(omega)
    assert len(shell) == 12 and shell & active == {sample}
    assert shell-active <= boundary(active) and not set(adjacent(hole)).intersection(shell)
    records = []
    def target_counts(domain_with_target, pins):
        # A fixed target removed from the graph must still satisfy its incident pins.
        blocked = {pins[q] for q in adjacent(U) if q in pins}
        return [0 if c in blocked else partition(domain_with_target-{U}, pins | {U: c})
                for c in COLORS]
    for changed in (0, 1):
        ext = {p: (p[0]+2*p[1]+3) % 5 for p in boundary(active)}
        ext.update({defect: changed, hole: hole_color})
        assert all(ext.get(q) != c for p, c in ext.items() for q in adjacent(p))
        # Condition on the one sampled shell site. All other shell sites are
        # missing from the original domain and must use their actual original pins.
        sample_colors = set(COLORS) - {ext[q] for q in adjacent(sample) if q in ext}
        conditioned_sum = [0]*5
        for frozen in sorted(sample_colors):
            outside = {q: ext[q] for q in shell if q != sample} | {sample: frozen}
            table = filled_joint(omega, outside, hole)
            original = ext | {sample: frozen}
            counts = target_counts(active-{sample}, original)
            assert counts == table[hole_color]
            conditioned_sum = [a+b for a, b in zip(conditioned_sum, counts)]
            unpinned = sum(map(sum, table))
            prob = Fraction(sum(counts), unpinned)
            assert prob >= Fraction(1, 5**5)
            records.append({"y": changed, "sampled_shell_color": frozen, "Z_filled": unpinned,
                            "Z_pinned": sum(counts), "target_counts": counts, "P_fix": str(prob)})
        # The two laws need not mix over sampled shell colors with the same weights.
        full_counts = target_counts(active, ext)
        assert conditioned_sum == full_counts
    return records


def forced_arms():
    # A changed exterior vertex may constrain several active sites at once.
    arms = list(adjacent(U))
    pins = {(2, 0): 2, (-2, 0): 2, (0, 2): 2, (0, -2): 2,
            (1, 1): 3, (-1, -1): 3, (1, -1): 4, (-1, 1): 4}
    costs = []
    for kept in (arms[-1:], [q for q in arms if q[1] >= 0], arms):
        for color in (0, 1):
            rim = {p: (color if p == U else pins[p]) for p in boundary(set(kept))}
            assert all(rim.get(q) != c for p, c in rim.items() for q in adjacent(p))
            fillings = [w for w in product(COLORS, repeat=len(kept))
                        if all(all(rim[q] != a for q in adjacent(p)) for p, a in zip(kept, w))]
            assert fillings == [(1-color,)*len(kept)]
        costs.append(len(kept))
    assert costs == [1, 3, 4]
    return costs


def incompatible_pins():
    """Two adjacent holes prescribed equal in the crossing-edge convention."""
    omega = set(product(range(4), range(3)))
    h, k = (1, 1), (2, 1)
    holes = {h, k}
    # The active sites form this ten-cycle after the holes are removed.
    cycle = [(0, 0), (1, 0), (2, 0), (3, 0), (3, 1), (3, 2),
             (2, 2), (1, 2), (0, 2), (0, 1)]
    assert set(cycle) == omega-holes
    near = boundary(holes)
    assert near <= set(cycle) and not holes.intersection(boundary(omega))
    results = []
    for wall_color in (0, 1):
        shell = {p: (p[0]+2*p[1]+3) % 5 for p in boundary(omega)}
        shell[4, 1] = wall_color
        assigned = {}
        total = 0
        weighted = [0]*5
        def visit(i):
            nonlocal total
            if i < len(cycle):
                p = cycle[i]
                allowed = set(COLORS)-{(assigned | shell).get(q) for q in adjacent(p)}
                for c in allowed:
                    assigned[p] = c
                    visit(i+1)
                assigned.pop(p)
                return
            a = set(COLORS)-{assigned.get(q) for q in adjacent(h)}
            b = set(COLORS)-{assigned.get(q) for q in adjacent(k)}
            extensions = sum(c != d for c, d in product(a, b))
            assert extensions > 0
            total += extensions
            if all(assigned[p] != 2 for p in near):
                # Every completion of this active word has weight 1/extensions.
                weighted[assigned[U]] += 1
        visit(0)
        assert total == partition(omega, shell)
        original = shell | {h: 2, k: 2}
        forbidden = {original[q] for q in adjacent(U) if q in original}
        clipped_counts = [0 if c in forbidden else partition(set(cycle)-{U}, original | {U: c})
                          for c in COLORS]
        assert clipped_counts == weighted
        mass = Fraction(sum(weighted), total)
        assert mass >= Fraction(1, 5**len(holes | near))
        results.append({"wall_color": wall_color, "simultaneous_pin_probability": "0",
                        "Z_filled": total, "Z_clipped": sum(weighted),
                        "E_weight": str(mass), "clipped_target_counts": weighted})
    return results


def solve():
    return {"mixed_shell_cases": shell_test(), "adjacent_incompatible_holes": incompatible_pins(),
            "forced_arm_Hamming_costs": forced_arms()}


if __name__ == "__main__":
    import json
    if not __debug__:
        raise SystemExit("Assertions are required.")
    print(json.dumps(solve(), indent=2))
