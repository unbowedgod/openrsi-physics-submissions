"""Exact facet enumeration of STAB_2 (60 vertices in R^15) with cddlib (GMP), and Clifford orbits.

Output: facets_n2.json, a list of orbit representatives {f: [16 ints, f_I = 0], b: int, orbit_size: int}.
Each facet is sum_{Q != I} f_Q x_Q <= b, primitive and integral.
"""
import json, math
from fractions import Fraction
import numpy as np
import cdd.gmp as cg
from pauli import stabilizer_vectors, clifford_generators, act, labels


def primitive(row):
    """row = [b, -a_1..-a_m] with b - a.x >= 0 -> integer primitive (a, b)."""
    fr = [Fraction(v) for v in row]
    den = 1
    for v in fr:
        den = den * v.denominator // math.gcd(den, v.denominator)
    ints = [int(v * den) for v in fr]
    g = 0
    for v in ints:
        g = math.gcd(g, abs(v))
    ints = [v // g for v in ints]
    return [-v for v in ints[1:]], ints[0]


def main():
    S = stabilizer_vectors(2)
    V = [[1] + [int(v) for v in s[1:]] for s in S]          # drop identity coordinate
    mat = cg.matrix_from_array(V, rep_type=cg.RepType.GENERATOR)
    poly = cg.polyhedron_from_matrix(mat)
    H = cg.copy_inequalities(poly)
    assert not H.lin_set, 'polytope should be full-dimensional'
    facets = [primitive(r) for r in H.array]
    print('facets:', len(facets))
    Svec = S[:, 1:].astype(object)
    # validity + facet check (exact integers)
    for a, b in facets:
        vals = [sum(ai * int(si) for ai, si in zip(a, s)) for s in Svec]
        assert max(vals) == b
        tight = np.array([[1] + list(map(int, s)) for s, v in zip(Svec, vals) if v == b], dtype=float)
        assert np.linalg.matrix_rank(tight) == 15
    # orbits under Clifford generators (signed permutations of the 16 Pauli coordinates)
    gens = clifford_generators(2)
    key = {}
    for idx, (a, b) in enumerate(facets):
        key[(tuple([0] + a), b)] = idx
    parent = list(range(len(facets)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for idx, (a, b) in enumerate(facets):
        f = np.array([0] + a)
        for g in gens:
            k2 = (tuple(int(v) for v in act(g, f)), b)
            j = key[k2]                                      # image must be another facet
            ri, rj = find(idx), find(j)
            if ri != rj:
                parent[ri] = rj
    orbits = {}
    for i in range(len(facets)):
        orbits.setdefault(find(i), []).append(i)
    reps = []
    for r, members in sorted(orbits.items(), key=lambda t: -len(t[1])):
        # pick the lexicographically smallest member as representative
        best = min(members, key=lambda i: (facets[i][1], sorted(map(abs, facets[i][0]), reverse=True), facets[i][0]))
        a, b = facets[best]
        tight = sum(1 for s in Svec if sum(ai * int(si) for ai, si in zip(a, s)) == b)
        reps.append({'f': [0] + a, 'b': b, 'orbit_size': len(members), 'tight_vertices': tight,
                     'support': sum(1 for v in a if v), 'labels': {l: c for l, c in zip(labels(2), [0] + a) if c}})
    for r in reps:
        print(r['orbit_size'], 'b =', r['b'], 'support', r['support'], 'tight', r['tight_vertices'], r['labels'])
    print('orbits:', len(reps), 'total', sum(r['orbit_size'] for r in reps))
    json.dump(reps, open('facets_n2.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
