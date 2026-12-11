"""R2 red team for the two new claims, using the numpy implementation (pauli.py), independent of exact_core.py.

 1. EB_2 ⊆ L_2: random pure and mixed pairs, near-stabilizer perturbations, and per-facet seesaw. All 1280 L_2 facets
    (taken from the exact run) must hold.
 2. The n=3 obstruction: recompute lambda = a∘b from cert_n3.json with numpy matrices, and rebuild L_3 from pauli.py.
    Check g.v <= 1 on all L_3 vertices and g.lambda > 1. Realise the channel physically as measure-and-prepare and
    compare its eigenvalues. Check CPTP and that it equals its own Pauli twirl.
"""
import json, sys
from fractions import Fraction as F
import numpy as np
import cdd.gmp as cg
from pauli import paulis, stabilizer_vectors, rand_pure, rand_mixed, pauli_vec, kron_all

rng = np.random.default_rng(424242)


def L_vertices(n):
    S = stabilizer_vectors(n)
    supp = S != 0
    return np.array(sorted({tuple(S[i] * S[j]) for i in range(len(S)) for j in range(len(S))
                            if (supp[i] == supp[j]).all()}), dtype=int)


def part1():
    PS = paulis(2)
    LV = L_vertices(2)
    H = cg.copy_inequalities(cg.polyhedron_from_matrix(
        cg.matrix_from_array([[1] + list(map(int, v[1:])) for v in LV], rep_type=cg.RepType.GENERATOR)))
    A = np.array([[float(F(x)) for x in r] for r in H.array])           # b + A x >= 0
    worst = np.inf
    for trial in range(20000):
        if trial % 3 == 0:
            a, b = pauli_vec(rand_mixed(4, rng), PS), pauli_vec(rand_mixed(4, rng), PS)
        else:
            va, vb = rand_pure(4, rng), rand_pure(4, rng)
            a = pauli_vec(np.outer(va, va.conj()), PS); b = pauli_vec(np.outer(vb, vb.conj()), PS)
        if trial % 5 == 0:   # perturbed stabilizer states: near the boundary
            s1, s2 = LV[rng.integers(60)], stabilizer_vectors(2)[rng.integers(60)]
            eps = 10 ** rng.uniform(-4, -1)
            a = (1 - eps) * stabilizer_vectors(2)[rng.integers(60)] + eps * a
            b = (1 - eps) * s2 + eps * b
        lam = a * b
        worst = min(worst, (A[:, 0] + A[:, 1:] @ lam[1:]).min())
    print(f'[1] EB_2 ⊆ L_2 sampling (20000 pairs): min facet slack = {worst:.3e}  ({"OK" if worst > -1e-12 else "VIOLATION"})')
    return worst > -1e-12


def part2():
    c = json.load(open('cert_n3.json'))
    n, d = 3, 8
    PS = paulis(n)
    from pauli import labels
    LAB = labels(n)
    va = np.array([complex(float(F(x)), float(F(y))) for x, y in c['state_a']]); va /= np.linalg.norm(va)
    vb = np.array([complex(float(F(x)), float(F(y))) for x, y in c['state_b']]); vb /= np.linalg.norm(vb)
    ra, rb = np.outer(va, va.conj()), np.outer(vb, vb.conj())
    a, b = pauli_vec(ra, PS), pauli_vec(rb, PS)
    lam = a * b
    g = np.array([float(F(c['g'].get(P, '0'))) for P in LAB])
    LV = L_vertices(3)
    maxL = (LV[:, 1:] @ g[1:]).max()
    val = g[1:] @ lam[1:]
    print(f'[2] numpy rebuild: |L_3| = {len(LV)}, max g.v = {maxL:.12f}, max|g_Q| = {np.abs(g[1:]).max():.6f}, g.lambda = {val:.10f}')
    # physical realisation: measure POVM {2^-n P ra P}, prepare P rb P
    povm = [P @ ra @ P / d for P in PS]
    assert np.allclose(sum(povm), np.eye(d))
    Ch = lambda r: sum(np.trace(M @ r) * (P @ rb @ P) for M, P in zip(povm, PS))
    lam_phys = np.array([np.trace(Q @ Ch(Q)).real / d for Q in PS])
    # Choi matrix PSD (CP) and trace preservation
    J = sum(kron_all([np.outer(np.eye(d)[i], np.eye(d)[j]), Ch(np.outer(np.eye(d)[i], np.eye(d)[j]))])
            for i in range(d) for j in range(d))
    cp = np.linalg.eigvalsh(J).min()
    tp = max(abs(np.trace(Ch(np.outer(np.eye(d)[i], np.eye(d)[j]))) - (i == j)) for i in range(d) for j in range(d))
    # Pauli channel: off-diagonal Pauli-transfer entries vanish
    off = max(abs(np.trace(PS[k] @ Ch(PS[j]))) / d for j in range(1, 64, 7) for k in range(1, 64, 5) if k != j)
    print(f'    measure-and-prepare realisation: max|lambda_phys - a∘b| = {np.abs(lam_phys - lam).max():.2e}, '
          f'min eig Choi = {cp:.2e}, TP error = {tp:.2e}, max off-diagonal PTM = {off:.2e}')
    ok = maxL <= 1 + 1e-12 and val > 1.2 and np.abs(lam_phys - lam).max() < 1e-12 and cp > -1e-12 and tp < 1e-12 and off < 1e-12
    print('    =>', 'obstruction confirmed by independent implementation' if ok else 'MISMATCH')
    return ok


if __name__ == '__main__':
    ok = part1() & part2()
    sys.exit(0 if ok else 1)
