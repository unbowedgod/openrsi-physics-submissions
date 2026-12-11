"""Is EB_2 ⊆ L_2?  For each facet g.lambda <= h of L_2 (exact, cddlib), compute
   max_{alpha,beta pure} sum_Q g_Q a_Q b_Q   (lower bound by seesaw, upper bound by SDP: PPT, then DPS level 2).
Writes facets_L2.json (orbit representatives under Clifford + Pauli signed permutations)."""
import json, math
from fractions import Fraction
import numpy as np
import cdd.gmp as cg
import cvxpy as cp
from pauli import paulis, labels, clifford_generators, act, kron_all, rand_pure
from ppt2_in_L2 import L_vertices

n = 2
PS = paulis(n)
d = 2 ** n
labs = labels(n)


def facets_L():
    LV = L_vertices(n)
    mat = cg.matrix_from_array([[1] + list(map(int, v[1:])) for v in LV], rep_type=cg.RepType.GENERATOR)
    H = cg.copy_inequalities(cg.polyhedron_from_matrix(mat))
    out = []
    for r in H.array:
        fr = [Fraction(v) for v in r]
        den = 1
        for v in fr:
            den = den * v.denominator // math.gcd(den, v.denominator)
        ints = [int(v * den) for v in fr]
        g = 0
        for v in ints:
            g = math.gcd(g, abs(v))
        ints = [v // g for v in ints]
        out.append(([0] + [-v for v in ints[1:]], ints[0]))     # g.lambda <= h
    return LV, out


def orbit_reps(facets):
    # channel eigenvalues transform by UNSIGNED permutations under Clifford conjugation and by
    # commutation signs under composition with Paulis (Pauli gates are the generators with trivial perm)
    gens = [(p, s if (p == np.arange(len(p))).all() else np.ones_like(s)) for p, s in clifford_generators(n)]
    key = {(tuple(f), h): i for i, (f, h) in enumerate(facets)}
    parent = list(range(len(facets)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i, (f, h) in enumerate(facets):
        for gsp in gens:
            j = key[(tuple(int(v) for v in act(gsp, np.array(f))), h)]
            a, b = find(i), find(j)
            if a != b:
                parent[a] = b
    orb = {}
    for i in range(len(facets)):
        orb.setdefault(find(i), []).append(i)
    return [(facets[m[0]], len(m)) for m in orb.values()]


def seesaw(g, rng, starts=200, iters=100):
    PSarr = np.array(PS)
    pv = lambda s: np.real(np.einsum('i,kij,j->k', s.conj(), PSarr, s))
    best = -np.inf
    for _ in range(starts):
        a, b = rand_pure(d, rng), rand_pure(d, rng)
        for _ in range(iters):
            w, V = np.linalg.eigh(np.einsum('k,kij->ij', g * pv(b), PSarr)); a = V[:, -1]
            w, V = np.linalg.eigh(np.einsum('k,kij->ij', g * pv(a), PSarr)); b = V[:, -1]
        best = max(best, w[-1])
    return best


def sdp_bound(g, level):
    """max Tr[(sum g_Q Q⊗Q) rho] over rho on A⊗B that is PPT (level 1), or that has a PPT symmetric 2-extension on B (level 2)."""
    Wg = sum(gq * kron_all([Q, Q]) for gq, Q in zip(g, PS) if gq)
    if level == 1:
        rho = cp.Variable((d * d, d * d), hermitian=True)
        cons = [rho >> 0, cp.real(cp.trace(rho)) == 1, cp.partial_transpose(rho, [d, d], 1) >> 0]
        obj = cp.real(cp.trace(Wg @ rho))
    else:
        D = d ** 3                                            # A ⊗ B ⊗ B'
        rho = cp.Variable((D, D), hermitian=True)
        swap = np.zeros((d * d, d * d))
        for i in range(d):
            for j in range(d):
                swap[j * d + i, i * d + j] = 1
        Sw = np.kron(np.eye(d), swap)                         # swap B <-> B'
        cons = [rho >> 0, cp.real(cp.trace(rho)) == 1, Sw @ rho @ Sw.T == rho,
                cp.partial_transpose(rho, [d, d, d], 2) >> 0,
                cp.partial_transpose(rho, [d, d * d], 1) >> 0]
        obj = cp.real(cp.trace(np.kron(Wg, np.eye(d)) @ rho))
    p = cp.Problem(cp.Maximize(obj), cons)
    p.solve(solver='CLARABEL')
    return p.value


if __name__ == '__main__':
    LV, facets = facets_L()
    reps = orbit_reps(facets)
    print(f'L_2: {len(LV)} vertices, {len(facets)} facets, {len(reps)} orbits')
    rng = np.random.default_rng(5)
    out = []
    for (g, h), size in reps:
        lb = seesaw(np.array(g, dtype=float), rng)
        u1 = sdp_bound(np.array(g, dtype=float), 1)
        u2 = sdp_bound(np.array(g, dtype=float), 2) if u1 > h + 1e-6 else u1
        print(f'orbit size {size:5d}  h={h}  seesaw={lb:.8f}  PPT={u1:.8f}  DPS2={u2:.8f}  '
              f'{ {l: c for l, c in zip(labs, g) if c} }', flush=True)
        out.append({'g': g, 'h': h, 'orbit_size': size, 'seesaw': lb, 'ppt': u1, 'dps2': u2})
    json.dump(out, open('facets_L2.json', 'w'), indent=1)
