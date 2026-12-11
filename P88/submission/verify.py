"""P88 restricted partial result. Standalone exact verifier based on the Round 3 search."""

import ctypes
import hashlib
import itertools
import json
import math
import os
import platform
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path


HERE = Path(__file__).resolve().parent
FULL = 255
SPLITS = range(1, 128)
ATOMS = tuple(1 << i for i in range(8))


def pin_cpu():
    if sys.platform == 'win32':
        k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = ctypes.c_void_p
        process = ctypes.c_void_p(k.GetCurrentProcess())
        mask, system = ctypes.c_size_t(), ctypes.c_size_t()
        if not k.GetProcessAffinityMask(process, ctypes.byref(mask), ctypes.byref(system)):
            raise OSError('GetProcessAffinityMask')
        one = mask.value & -mask.value
        if not k.SetProcessAffinityMask(process, ctypes.c_size_t(one)):
            raise OSError('SetProcessAffinityMask')
        if not k.GetProcessAffinityMask(process, ctypes.byref(mask), ctypes.byref(system)) or mask.value != one:
            raise RuntimeError('Could not confirm single-CPU affinity')
    elif hasattr(os, 'sched_getaffinity'):
        os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
        if len(os.sched_getaffinity(0)) != 1:
            raise RuntimeError('Could not confirm single-CPU affinity')
    else:
        raise SystemExit('One-CPU replay requires Windows or sched_setaffinity support')


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_json(name):
    return json.loads((HERE / name).read_bytes())


def coord(s):
    return min(s, FULL ^ s)


def rank_of(s):
    return min(s.bit_count(), 8 - s.bit_count())


def quadrants(f, g):
    return f & g, f & (FULL ^ g), (FULL ^ f) & g, FULL ^ (f | g)


def nested(f, v):
    return f != v and 0 in quadrants(f, v)


def pair(a, b):
    return (a, b) if a < b else (b, a)


def boundary(cycle):
    return zip(cycle, cycle[1:] + cycle[:1])


def normalize(cycle):
    c = tuple(cycle)
    i = c.index(min(c))
    c = c[i:] + c[:i]
    return min(c, c[:1] + c[:0:-1])


def diamonds():
    # Generate ordered nonempty shores of each conditioning pair. The component
    # opposite T is U. Split the labels left over into two unordered exchanges.
    edges = {}
    for t in range(1, FULL):
        for u in range(t + 1, FULL):
            if t & u:
                continue
            rest = FULL ^ (t | u)
            x = (rest - 1) & rest
            while x:
                y = rest ^ x
                if x < y:
                    f, g = pair(coord(t | x), coord(t | y))
                    v, w = pair(coord(t), coord(u))
                    key = (f, g, v, w)
                    assert key not in edges
                    edges[key] = (t, u, x, y)
                x = (x - 1) & rest
    return edges


def all_cycles(adjacency, lower, upper, fixed=None):
    """Simple unoriented cycles in a simple local graph. Keys are opposite cells."""
    eligible = set(adjacency) if fixed is None else set(fixed)
    if not lower <= len(eligible):
        return
    for start in sorted(eligible):
        def paths(path, used):
            last = path[-1]
            if len(path) >= lower and start in adjacency[last] and path[1] < last:
                yield tuple(path)
            if len(path) < upper:
                for step in sorted(adjacency[last]):
                    if step > start and step in eligible and step not in used:
                        yield from paths(path + [step], used | {step})
        yield from paths([start], {start})
        if fixed is not None:
            break


def token_table(edges):
    # Negative IDs denote vertices. For a fixed cell and two incident cells
    # of the opposite kind, the CMI quartet is uniquely determined.
    tables = defaultdict(lambda: defaultdict(dict))
    for e in edges:
        f, g, v, w = e
        for cell, a, b in ((f, -v, -w), (g, -v, -w), (-v, f, g), (-w, f, g)):
            assert b not in tables[cell][a]
            tables[cell][a][b] = tables[cell][b][a] = e
    return tables


def component(adj, first):
    seen = {first}
    stack = [first]
    while stack:
        for v in adj[stack.pop()]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return seen


def field_rank(rows, prime):
    pivots = {}
    for raw in rows:
        row = {j: a % prime for j, a in raw.items() if a % prime}
        while row:
            pivot = min(row)
            if pivot not in pivots:
                scale = pow(row[pivot], -1, prime)
                pivots[pivot] = {j: a * scale % prime for j, a in row.items()}
                break
            scale = row[pivot]
            for j, a in pivots[pivot].items():
                value = (row.get(j, 0) - scale * a) % prime
                if value:
                    row[j] = value
                else:
                    row.pop(j, None)
    return len(pivots)


def surface(polygons, tables):
    """Check face boundaries, primal/dual connectivity, links and orientability.
    Edges retain both face and both vertex labels, also for parallel edges."""
    incidences = defaultdict(list)
    links = defaultdict(lambda: defaultdict(list))
    primal, dual = defaultdict(set), defaultdict(dict)
    vertices = set().union(*map(set, polygons.values()))
    assert not (vertices & polygons.keys())
    for f, cycle in polygons.items():
        assert len(cycle) >= 4 and len(cycle) == len(set(cycle))
        assert set(cycle) == {v for v in vertices if nested(f, v)}
        for i, (v, w) in enumerate(boundary(cycle)):
            e = tables[f][-v][-w]
            assert f in e[:2] and pair(v, w) == e[2:]
            incidences[e].append((f, (1 if v < w else -1)))
            primal[v].add(w)
            primal[w].add(v)
            prev = tables[f][-cycle[i-1]][-v]
            links[v][prev].append(e)
            links[v][e].append(prev)
    if any(len(darts) != 2 for darts in incidences.values()):
        return 'open', Counter(map(len, incidences.values())), None
    for edge, ((f, s), (g, t)) in incidences.items():
        assert pair(f, g) == edge[:2] and f != g
        # A multigraph may have two different edges between the same faces.
        dual[f].setdefault(g, []).append(-s * t)
        dual[g].setdefault(f, []).append(-s * t)
    assert component(primal, next(iter(vertices))) == vertices
    assert component(dual, next(iter(polygons))) == set(polygons)
    for ring in links.values():
        assert all(len(adj) == 2 for adj in ring.values())
        if len(component(ring, next(iter(ring)))) != len(ring):
            return 'bad_link', None, None
    orientation = {next(iter(polygons)): 1}
    stack = list(orientation)
    orientable = True
    while stack:
        f = stack.pop()
        for g, signs in dual[f].items():
            for sign in signs:
                needed = orientation[f] * sign
                if g not in orientation:
                    orientation[g] = needed
                    stack.append(g)
                elif orientation[g] != needed:
                    orientable = False
    vef = len(vertices), len(incidences), len(polygons)
    chi = vef[0] - vef[1] + vef[2]
    if chi == 0:
        name = 'torus' if orientable else 'klein'
    else:
        name = ('orientable' if orientable else 'nonorientable') + '_chi_' + str(chi)
    if chi == 0:
        d2 = [dict(darts) for darts in incidences.values()]
        assert [vef[2] - field_rank(d2, p) for p in (2, 3)] == [1, int(orientable)]
    return name, vef, frozenset(incidences)


class CornerSearch:
    """Bipartite CSP. Every active cell has one connected cyclic link/boundary.

    At an incidence, two active cells must each show the same unordered pair
    of quartet IDs. An inactive neighbor requires the corner to be absent.
    An active cell omitting a nested corner forces that neighbor inactive.
    """

    def __init__(self, faces, max_length, tables):
        vertices = sorted({v for f in faces for v in tables[f]})
        self.labels = faces + vertices
        self.nfaces = len(faces)
        self.cycles = []
        self.large = []
        self.rules = []
        self.neighbors = []
        corner_masks = []
        signatures = []
        for i, cell in enumerate(self.labels):
            positive = cell > 0
            neighbors = [j for j, other in enumerate(self.labels)
                         if (other > 0) != positive and
                         (cell == -other or nested(abs(cell), abs(other)))]
            self.neighbors.append(neighbors)
            adj = tables[cell]
            cycles = [()] + list(all_cycles(adj, 4 if positive else 3,
                                             max_length if positive else len(adj)))
            self.cycles.append(cycles)
            self.large.append(sum(1 << k for k, c in enumerate(cycles)
                                  if positive and len(c) > 4))
            masks = defaultdict(lambda: defaultdict(int))
            sigs = []
            for k, c in enumerate(cycles):
                sig = {a: pair(adj[a][c[s-1]], adj[a][c[(s+1) % len(c)]])
                       for s, a in enumerate(c)}
                sigs.append(sig)
                for j in neighbors:
                    masks[j][sig.get(self.labels[j])] |= 1 << k
            signatures.append(sigs)
            corner_masks.append(masks)
        for i, sigs in enumerate(signatures):
            rules = []
            for k, sig in enumerate(sigs):
                constraints = []
                for j in self.neighbors[i]:
                    corner = sig.get(self.labels[j])
                    allowed = corner_masks[j][i].get(corner, 0) if corner or k == 0 else 1
                    constraints.append((j, allowed))
                rules.append(constraints)
            self.rules.append(rules)
        self.domain = [(1 << len(cycles))-1 for cycles in self.cycles]
        self.nodes = 0

    def visit(self, domains, done, choice, k, cap, callback):
        self.nodes += 1
        ds = domains.copy()
        ds[choice] = 1 << k
        queue = [(choice, k)]
        while queue:
            i, which = queue.pop()
            if done >> i & 1:
                continue
            done |= 1 << i
            for j, allowed in self.rules[i][which]:
                old = ds[j]
                new = old & allowed
                if not new:
                    return
                if new != old:
                    ds[j] = new
                    if new & (new - 1) == 0:
                        queue.append((j, new.bit_length() - 1))
        if cap is not None and sum(ds[i] & ~self.large[i] == 0
                                   for i in range(self.nfaces)) > cap:
            return
        required = [(d.bit_count(), i) for i, d in enumerate(ds)
                    if not d & 1 and not (done >> i & 1)]
        if not required:
            # Optional cells can all be set inactive together. Only the root's
            # connected component is requested. Every active corner already closed.
            polys = {self.labels[i]: tuple(-v for v in self.cycles[i][d.bit_length()-1])
                     for i, d in enumerate(ds[:self.nfaces]) if not d & 1}
            callback(polys)
            return
        _, i = min(required)
        d = ds[i]
        while d:
            bit = d & -d
            d ^= bit
            self.visit(ds, done, i, bit.bit_length()-1, cap, callback)


def elementary(edges, cap):
    census = defaultdict(Counter)
    klein = defaultdict(list)
    nodes = {}
    for r, length in [(2, 4), (3, 4), (3, 6), (4, 4), (4, 6), (4, 8)]:
        tables = token_table(e for e, (_, _, x, y) in edges.items()
                             if x in ATOMS and y in ATOMS and rank_of(e[0]) == r)
        search = CornerSearch([f for f in SPLITS if rank_of(f) == r], length, tables)
        root = search.labels.index((1 << r)-1)
        first = next(i for i, c in enumerate(search.cycles[root]) if len(c) == length)

        def count(polygons):
            kind, _, _ = surface(polygons, tables)
            profile = tuple(sorted((len(c) for c in polygons.values() if len(c) > 4),
                                   reverse=True))
            census[r, profile][kind] += 1
            if kind == 'klein':
                support = (tuple(sorted(polygons)), tuple(sorted(set().union(*map(set, polygons.values())))))
                klein[profile].append(support)

        search.visit(search.domain, 0, root, first, cap, count)
        nodes[r, length] = search.nodes
    return census, klein, nodes


def fixed_support(edges, fs, vs, elementary_only=False):
    fs, vs = set(fs), set(vs)
    allowed = {e: blocks for e, blocks in edges.items()
               if e[0] in fs and e[1] in fs and e[2] in vs and e[3] in vs
               and (not elementary_only or all(b in ATOMS for b in blocks[2:]))}
    tables = token_table(allowed)
    menus = {}
    for f in sorted(fs):
        corners = {-v for v in vs if nested(f, v)}
        menus[f] = [normalize([-v for v in c]) for c in all_cycles(
            tables[f], len(corners), len(corners), corners)] if len(corners) >= 4 else []
    return tables, menus, set(allowed)


def choices(tables, menus):
    for seq in itertools.product(*menus.values()):
        polys = dict(zip(menus, seq))
        yield polys, surface(polys, tables)


def star(d):
    return tuple(min((d & s).bit_count(), (d & (FULL ^ s)).bit_count()) for s in SPLITS)


def rational_rank(rows):
    basis = {}
    for raw in rows:
        row = {k: v for k, v in raw.items() if v}
        while row:
            p = min(row)
            if p not in basis:
                basis[p] = row
                break
            old = basis[p]
            a, b = row[p], old[p]
            row = {j: b * row.get(j, 0) - a * old.get(j, 0) for j in row.keys() | old.keys()}
            denom = math.gcd(*row.values()) or 1
            row = {j: v // denom for j, v in row.items() if v}
    return len(basis)


def certificate_signs(record):
    f, v = set(record['faces']), set(record['vertices'])
    assert len(f) >= 15 and v and not f & v and f | v <= set(SPLITS)
    optional = {s for s in SPLITS if s not in f | v and all(not nested(s, a) for a in f)}
    w = [0] * 128
    for leaf, z in record['star_multipliers'].items():
        d = int(leaf)
        assert type(z) is int and 1 <= d <= FULL and d.bit_count() >= 2
        assert z >= 0 or d.bit_count() == 2
        for s, h in enumerate(star(d), 1):
            w[s] += z * h
    assert all(w[s] <= 0 for s in f) and all(w[s] >= 0 for s in v | optional)
    signed = [w[s] for s in f] + [-w[s] for s in v]
    assert min(signed) < 0
    return len(optional), sum(a < 0 for a in signed), sum(signed)


def permutations_of_cuts():
    for perm in itertools.permutations(ATOMS):
        raw = [0]
        for bit in perm[:7]:
            raw += [s | bit for s in raw]
        yield tuple(map(coord, raw))


def match_orbits(reps, pool):
    by_size = defaultdict(set)
    for f, v in pool:
        by_size[len(f), len(v)].add((f, v))
    hits = [set() for _ in reps]
    sizes = [(len(r['faces']), len(r['vertices'])) for r in reps]
    face_sets = {s: {f for f, v in bucket} for s, bucket in by_size.items()}
    for perm in permutations_of_cuts():
        for i, r in enumerate(reps):
            size = sizes[i]
            f = tuple(sorted(map(perm.__getitem__, r['faces'])))
            if f in face_sets.get(size, ()):
                v = tuple(sorted(map(perm.__getitem__, r['vertices'])))
                if (f, v) in by_size[size]:
                    hits[i].add((f, v))
    return hits


def support_audit(edges, record):
    fs, vs = record['faces'], record['vertices']
    tables, menus, available = fixed_support(edges, fs, vs)
    _, elem_menus, _ = fixed_support(edges, fs, vs, True)
    assert all(sorted(menus[f]) == sorted(elem_menus[f]) for f in fs)
    kinds, options, unused, bad_contacts = Counter(), [], [], []
    for polys, (kind, info, used) in choices(tables, menus):
        kinds[kind] += 1
        if kind == 'open':
            options.append((kind, sorted(info.items())))
            continue
        options.append((kind, info))
        unused.append(len(available - used))
        bad_contacts.append(sum(bool((common := set(polys[f]) & set(polys[g])))
                                and len(common) != 1 and
                                (len(common) != 2 or (f, g, *sorted(common)) not in used)
                                for f, g in itertools.combinations(sorted(fs), 2)))
    assert kinds['klein'] == 1 and sum(kinds.values()) == kinds['klein'] + kinds['open']
    return certificate_signs(record), {f: cs for f, cs in menus.items() if len(cs) > 1}, options, unused, bad_contacts


def example(edges):
    data = read_json('seven_party_example.json')
    normal = {int(s): c for s, c in data['normal'].items()}
    fs = {s for s in normal if normal[s] > 0}
    vs = {s for s in normal if normal[s] < 0}
    tables, menus, _ = fixed_support(edges, fs, vs)
    assert len(fs) == len(vs) == 20 and all(len(cs) == 1 and len(cs[0]) == 4 for cs in menus.values())
    (polys, (kind, vef, used)), = choices(tables, menus)
    assert kind == 'klein' and vef == (20, 40, 20)
    assert polys == {int(s): normalize(list(map(coord, c))) for s, c in data['face_cycles'].items()}
    assert len({tuple(bool(s & a) for s in fs) for a in ATOMS}) == 8
    coefficient_sum, summands, cmi = Counter(), Counter(), []
    exchanged = set()
    for f, g, v, w in sorted(used):
        t, u, x, y = edges[f, g, v, w]
        assert x in ATOMS and y in ATOMS
        row = {f: 1, g: 1, v: -1, w: -1}
        cmi.append(row)
        coefficient_sum.update(row)
        summands[tuple(sorted(row.items()))] += 1
        exchanged.add(pair(x, y))
        for bit in ATOMS:
            a, b = bool((t | x) & bit), bool((t | y) & bit)
            assert (a and b, a or b) == (bool(t & bit), bool((FULL ^ u) & bit))
    for s in data['cmi_summands']:
        t, x, y = (s[key] for key in ('condition', 'first', 'second'))
        assert x in ATOMS and y in ATOMS and not (t & (x | y) or x & y)
        row = {coord(t | x): 1, coord(t | y): 1, coord(t): -1, coord(t | x | y): -1}
        summands[tuple(sorted(row.items()))] -= 1
    assert not any(summands.values()) and dict(coefficient_sum) == normal
    assert Counter(normal.values()) == {4: 20, -3: 6, -4: 8, -5: 6}
    assert math.gcd(*normal.values()) == 1
    cube = list(itertools.product((0, 1), repeat=2))
    def compare(p):
        return min(p), max(p)
    for a, b in itertools.product(cube, repeat=2):
        assert sum(x != y for x, y in zip(compare(a), compare(b))) <= sum(x != y for x, y in zip(a, b))
    mi = [{coord(x): 1, coord(y): 1, coord(x | y): -1} for x, y in sorted(exchanged)]
    assert len(mi) == 19
    ranks = [rational_rank(cmi), rational_rank(cmi + mi)]
    assert ranks == [34, 53] == [field_rank(cmi, 101), field_rank(cmi + mi, 101)]
    even = {d: star(d) for d in range(1, 256) if d.bit_count() % 2 == 0}
    assert field_rank([dict(enumerate(row, 1)) for row in even.values()], 101) == 127
    tight = [d for d, row in even.items() if sum(c * row[s-1] for s, c in normal.items()) == 0]
    assert len(tight) == 11
    assert (data['vertices'], data['edges'], data['faces']) == vef
    assert data['distinct_exchanged_pairs'] == len(mi)
    assert data['rational_rank_of_CMI_normals'] == ranks[0]
    assert data['saturation_span_upper_bound'] == 127 - ranks[0]
    print('example VEF', vef, 'unique block cycles', len(polys), 'coefficient histogram',
          sorted(Counter(normal.values()).items()), 'ranks', ranks, 'ambient 127', 'tight even stars', tight)
    return normal, cmi, mi


def pair_graphs():
    rows = read_json('pair_graphs.json')
    reps = [set(row) for row in rows]
    for row, graph in zip(rows, reps):
        assert len(row) == len(graph) >= 4
        assert all(type(e) is int and 0 < e < FULL and e.bit_count() == 2 for e in graph)
        deg = {a: sum(bool(a & e) for e in graph) for a in ATOMS}
        assert len({sum(deg[a] for a in ATOMS if a & e) for e in graph}) == 1
    # Count every labeled graph having the required degree-sum property by
    # residual degree recursion, and compare with disjoint permutation orbits.
    labelled, sorted_realizations = 0, 0
    for degrees in itertools.combinations_with_replacement(range(8), 8):
        if sum(degrees) < 8 or sum(degrees) % 2:
            continue
        dsum = degrees[-1] + next(d for d in degrees if d)
        if any(d > sum(i != j and degrees[j] + d == dsum for j in range(8))
               for i, d in enumerate(degrees)):
            continue

        @lru_cache(None)
        def remaining(i, residual):
            if i == 8:
                return 1
            possible = [j for j in range(i+1, 8) if residual[j] and degrees[i] + degrees[j] == dsum]
            count = 0
            for partners in itertools.combinations(possible, residual[i]):
                tail = list(residual)
                tail[i] = 0
                for j in partners:
                    tail[j] -= 1
                count += remaining(i+1, tuple(tail))
            return count

        ways = remaining(0, degrees)
        remaining.cache_clear()
        sorted_realizations += ways
        labelled += ways * (math.factorial(8) // math.prod(math.factorial(n) for n in Counter(degrees).values()))
    # Map degree classes into consecutive label slots. Canonical representatives
    # identify duplicates. Count the stabilizer by the multiplicity of a minimum.
    keys, orbit_total = set(), 0
    for graph in reps:
        classes = defaultdict(list)
        for a in ATOMS:
            classes[sum(bool(a & e) for e in graph)].append(a)
        grouped = [classes[d] for d in sorted(classes)]
        best, multiplicity = None, 0
        ij = [(a, e ^ a) for e in graph for a in [e & -e]]
        for ordering in itertools.product(*(itertools.permutations(g) for g in grouped)):
            mp = dict(zip(itertools.chain.from_iterable(ordering), ATOMS))
            code = tuple(sorted(mp[a] | mp[b] for a, b in ij))
            if best is None or code < best:
                best, multiplicity = code, 1
            elif code == best:
                multiplicity += 1
        assert best not in keys
        keys.add(best)
        orbit_total += math.factorial(8) // multiplicity
    assert orbit_total == labelled == 65823 and sorted_realizations == 47079 and len(reps) == 50
    print('pair graph classes', len(reps),
          'sorted degree realizations', sorted_realizations, 'labeled orbit and DP totals', orbit_total)
    return reps


def fixed_vertex_maps(blocks, edges, ranks):
    m = len(blocks)
    vertices = set(map(coord, blocks))
    costs = {}
    for f in SPLITS:
        if rank_of(f) in ranks and f not in vertices:
            left = sum(e & f == e for e in blocks)
            right = sum(not (e & f) for e in blocks)
            if left == right and left >= 2:
                costs[f] = left - 1
    # Remove individually impossible faces before constructing their circular orders.
    needed = (m+1)//2
    while costs:
        def fits(f):
            rest = sorted(c for g, c in costs.items() if g != f)
            return len(rest) >= needed-1 and costs[f] + sum(rest[:needed-1]) <= m
        edges_here = {e for e in edges if e[0] in costs and e[1] in costs and
                      e[2] in vertices and e[3] in vertices}
        tables = token_table(edges_here)
        bad = [f for f in costs if not fits(f) or any(len(tables[f][-v]) < 2
               for v in vertices if nested(f, v))]
        if not bad:
            break
        for f in bad:
            del costs[f]
    if not costs or any(sum(nested(f, v) for f in costs) < 3 for v in vertices):
        return Counter()
    masks, menus = {}, {}
    for f in costs:
        fixed = {-v for v in vertices if nested(f, v)}
        options = []
        for c in all_cycles(tables[f], len(fixed), len(fixed), fixed):
            es = [tables[f][a][b] for a, b in boundary(c)]
            shared = defaultdict(set)
            for e in es:
                g = e[1] if f == e[0] else e[0]
                shared[g].add(e)
            forced = {f, *shared}
            unpaid = sorted(costs[g] for g in costs if g not in forced)
            if sum(costs[g] for g in forced) + sum(unpaid[:max(0, needed-len(forced))]) <= m:
                options.append((tuple(-v for v in c), dict(shared)))
        menus[f] = options
        for k, (_, shared) in enumerate(options):
            for g in costs.keys() - {f}:
                key = f, g, frozenset(shared.get(g, ()))
                masks[key] = masks.get(key, 0) | (1 << k)
    found = Counter()
    all_options = {f: (1 << len(options))-1 for f, options in menus.items()}

    def grow(chosen, pending, permitted, cost):
        if not pending:
            if cost == m and set().union(*map(set, chosen.values())) == vertices:
                kind, _, _ = surface(chosen, tables)
                if kind != 'bad_link':
                    found[kind, tuple(sorted({rank_of(f) for f in chosen}))] += 1
            return
        if cost + sum(costs[g] for g in pending) > m:
            return
        f = min(pending, key=lambda g: (permitted[g].bit_count(), g))
        bits = permitted[f]
        while bits:
            b = bits & -bits
            bits ^= b
            cycle, shared = menus[f][b.bit_length()-1]
            ds = {g: choices & masks.get((g, f, frozenset(shared.get(g, ()))), 0)
                  for g, choices in permitted.items() if g != f}
            waiting = (pending | shared.keys()) - chosen.keys() - {f}
            if all(ds.get(g, 0) for g in waiting):
                grow(chosen | {f: cycle}, waiting, ds, cost + costs[f])

    for f in sorted(costs):
        grow({}, {f}, {g: v for g, v in all_options.items() if g >= f}, 0)
    return found


def small_vertices(edges):
    graphs = pair_graphs()
    for r in (3, 4):
        found = Counter()
        for graph in graphs:
            found.update(fixed_vertex_maps(graph, edges, {r}))
        print('pair-only face rank', r, 'Euler-zero surfaces', sorted(found.items()))
        if r == 4:
            assert found == {('torus', (4,)): 4}
        else:
            assert found == {('torus', (3,)): 2}
    # At a selected singleton the common vertex weight is 2. All selected
    # pairs consequently have two degree-one ends. Each b,p is one S8 orbit.
    cases, total = 0, Counter()
    for b in range(1, 9):
        for p in range((8-b)//2 + 1):
            if b+p < 4:
                continue
            blocks = set(ATOMS[:b]) | {ATOMS[i] | ATOMS[i+1] for i in range(b, b+2*p, 2)}
            found = fixed_vertex_maps(blocks, edges, {2, 3, 4})
            cases += 1
            total.update(found)
            print('singleton/pair', b, p, 'Euler-zero surfaces', sorted(found.items()))
    print('singleton cases', cases, 'total', sorted(total.items()))
    assert cases == 14 and not total


def check_census(edges):
    census, klein, nodes = elementary(edges, 6)
    prior = read_json('profile_controls.json')['prior_profiles']
    for row in prior:
        key = row['face_rank'], tuple(row['large_sides'])
        surfaces = {k: v for k, v in row['gluings'].items() if k != 'bad_link'}
        assert census.get(key, {}) == surfaces
    assert len(prior) == 28
    assert {key for key in census if len(key[1]) <= 5} <= {
        (row['face_rank'], tuple(row['large_sides'])) for row in prior}
    print('all 28 earlier profiles agree on every closed surface')
    bad = read_json('profile_controls.json')['pinched_map']
    pinched = {coord(int(f)): tuple(coord(v) for v in c) for f, c in bad.items()}
    assert surface(pinched, token_table(edges))[0] == 'bad_link'
    print('R1 pinched control rejected by disconnected vertex link')
    print('elementary root DFS states (rank,maximum size)', sorted(nodes.items()))
    for (r, profile), result in sorted(census.items()):
        print('nonempty surface profile', r, profile, sorted(result.items()))
    for h in range(7):
        number = sum(len(rows) for p, rows in klein.items() if len(p) == h)
        assert number == [192, 0, 24, 0, 88, 16, 57][h]
        print('large faces', h, 'rooted Klein maps', number)
    assert {p: len(rows) for p, rows in klein.items() if len(p) == 6} == {
        (6,)*6: 45, (8,8,6,6,6,6): 12}
    pool = {s: p for p, rows in klein.items() for s in rows}
    assert len(pool) == sum(map(len, klein.values())) == 377
    hist = Counter(len(f) for f, v in klein[()])
    assert hist == {20: 160, 24: 32}
    print('square Klein counts by F', sorted(hist.items()))
    reps = read_json('witnesses.json') + read_json('r3_six_witnesses.json')
    hits = match_orbits(reps, pool)
    assert len(reps) == 16 and sum(map(len, hits)) == len(set.union(*hits)) == len(pool)
    for i, (record, orbit) in enumerate(zip(reps, hits), 1):
        assert len(orbit) == record['rooted_supports'] and orbit
        assert all(pool[s] == tuple(record['large_sides']) for s in orbit)
        signs, ambiguous, options, unused, bad_contacts = support_audit(edges, record)
        choice_counts = Counter(kind for kind, _ in options)
        print('witness', i, 'orbit', len(orbit), 'optional, strict, signed sum', signs,
              'local choices', sorted(choice_counts.items()), 'unused quartets', unused,
              'improper face contacts', bad_contacts)
        if ambiguous:
            print('ambiguous face menus', sorted(ambiguous.items()))
            print('closure: nonclosed incidence histograms', sorted(Counter(
                tuple(hist) for kind, hist in options if kind == 'open').items()))
    print('rooted support partition', [len(hit) for hit in hits])


def main():
    if not __debug__:
        raise SystemExit('Verification requires assertions; remove -O.')
    pin_cpu()
    print('P88 local restricted proof | CPython', platform.python_version(), '| one logical CPU confirmed')
    for name in ('verify.py', 'pair_graphs.json', 'profile_controls.json', 'seven_party_example.json',
                 'witnesses.json', 'r3_six_witnesses.json'):
        print('sha256', name, sha((HERE / name).read_bytes()))
    edges = diamonds()
    assert len(edges) == 10206 and sum(x in ATOMS and y in ATOMS for _, _, x, y in edges.values()) == 868
    print('distinct CMI quartets: block 10206, elementary 868')
    example(edges)
    small_vertices(edges)
    check_census(edges)
    print('PASS | 320 + 57 rooted Klein maps | 12 + 4 exact exclusions | small vertices: 6 tori, 0 Klein | example: ranks 34, 53; saturation dimension <= 74 of 127')


if __name__ == '__main__':
    main()
