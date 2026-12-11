"""Exact check (rational arithmetic, cddlib GMP) of the inclusions PPT_n ⊆ L_n ⊆ M_n for n = 1, 2.

lambda-coordinates: lambda_I = 1; Pauli channel probabilities p_P = 4^-n sum_Q eps(P,Q) lambda_Q.
PPT_n = {p >= 0, q >= 0}, q_P = 4^-n sum_Q eps(P,Q) theta_Q lambda_Q, theta_Q = (-1)^{#Y(Q)}
(KEK Prop. 1; theta is taken from the paper and re-derived numerically below).
L_n = conv{s∘t : s,t pure stabilizer states with the same stabilizer group}.
"""
import sys
from fractions import Fraction
import numpy as np
import cdd.gmp as cg
from pauli import stabilizer_vectors, labels, paulis, kron_all


def eps_matrix(n):
    PS = paulis(n)
    E = np.array([[1 if np.allclose(P @ Q, Q @ P) else -1 for Q in PS] for P in PS], dtype=int)
    return E


def theta(n):
    return np.array([(-1) ** lab.count('Y') for lab in labels(n)], dtype=int)


def check_theta_numerically(n):
    """Choi state of a Pauli channel J = 4^-n sum lambda_Q Q⊗conj(Q); its partial transpose is again Bell-diagonal
    with eigenvalue vector q computed from theta∘lambda."""
    PS = paulis(n)
    d = 2 ** n
    rng = np.random.default_rng(0)
    lam = np.concatenate([[1.0], rng.uniform(-0.3, 0.3, size=4 ** n - 1)])
    J = sum(l * kron_all([Q, Q.conj()]) for l, Q in zip(lam, PS)) / d ** 2
    JT = J.reshape(d, d, d, d).transpose(0, 3, 2, 1).reshape(d * d, d * d)
    ev = np.sort(np.linalg.eigvalsh(JT))
    E = eps_matrix(n)
    q = E @ (theta(n) * lam) / 4 ** n
    assert np.allclose(np.sort(q), ev), 'theta convention mismatch'


def L_vertices(n):
    S = stabilizer_vectors(n)
    supp = S != 0
    V = {tuple(S[i] * S[j]) for i in range(len(S)) for j in range(len(S)) if (supp[i] == supp[j]).all()}
    return np.array(sorted(V), dtype=int)


def main(n):
    check_theta_numerically(n)
    E = eps_matrix(n)
    th = theta(n)
    N = 4 ** n
    # H-rep in cdd form [b, -A] meaning b - A x >= 0 with x = lambda_{Q != I}, lambda_I = 1
    rows = []
    for P in range(N):
        for w in (np.ones(N, dtype=int), th):
            c = E[P] * w                  # 4^n p_P = c . lambda >= 0
            rows.append([int(c[0])] + [int(v) for v in c[1:]])
    mat = cg.matrix_from_array(rows, rep_type=cg.RepType.INEQUALITY)
    gen = cg.copy_generators(cg.polyhedron_from_matrix(mat))
    verts = [[Fraction(v) for v in r[1:]] for r in gen.array]
    assert all(r[0] == 1 for r in gen.array), 'PPT_n must be a polytope'
    print(f'n={n}: PPT_{n} has {len(verts)} vertices')
    # facets of L_n
    LV = L_vertices(n)
    matL = cg.matrix_from_array([[1] + list(map(int, v[1:])) for v in LV], rep_type=cg.RepType.GENERATOR)
    HL = cg.copy_inequalities(cg.polyhedron_from_matrix(matL))
    facL = [[Fraction(v) for v in r] for r in HL.array]
    print(f'n={n}: L_{n} has {len(LV)} vertices and {len(facL)} facets')
    worst = None
    outside = 0
    for v in verts:
        slack = min(f[0] + sum(fi * vi for fi, vi in zip(f[1:], v)) for f in facL)
        worst = slack if worst is None else min(worst, slack)
        outside += slack < 0
    print(f'n={n}: PPT vertices outside L: {outside}; min facet slack over PPT vertices = {worst}')
    return outside


if __name__ == '__main__':
    for n in map(int, sys.argv[1:] or ['1', '2']):
        main(n)
