"""Exact proof (rational arithmetic, cddlib GMP) that EB_2 ⊆ P_2 := PPT_2 ∩ C_2 ⊆ L_2.

C_n = {lambda : sum_{Q in A} sigma_Q lambda_Q <= 1 for every maximal anticommuting set A and every sign pattern sigma}.
EB_n ⊆ C_n: for lambda = a∘b, sum_A |a_Q b_Q| <= (sum_A a_Q^2)^(1/2) (sum_A b_Q^2)^(1/2) <= 1. The second step is the anticommuting
lemma: for O = sum_A x_Q Q with sum x_Q^2 = 1 we have O^2 = I, so Tr(rho O) <= 1. Take x_Q = a_Q/||a_A||.
EB_n ⊆ PPT_n: separable Choi states are PPT.
Then P_2 ⊆ L_2 is checked by enumerating the vertices of P_2 and testing them against every facet of L_2.
"""
import itertools, json
from fractions import Fraction
import numpy as np
import cdd.gmp as cg
from ppt2_in_L2 import eps_matrix, theta, L_vertices
from clique_cover import anticommuting_cliques


def P_rows(n):
    N = 4 ** n
    Em, th = eps_matrix(n), theta(n)
    rows = []
    for P in range(N):
        for w in (np.ones(N, dtype=int), th):
            c = Em[P] * w
            rows.append([int(c[0])] + [int(v) for v in c[1:]])          # 4^n p_P >= 0, 4^n q_P >= 0
    for A in anticommuting_cliques(n):
        for sig in itertools.product((1, -1), repeat=len(A)):
            r = [1] + [0] * (N - 1)
            for q, s in zip(A, sig):
                r[q] = -s                                                 # 1 - sum sigma_Q lambda_Q >= 0
            rows.append(r)
    return rows


def main():
    n = 2
    rows = P_rows(n)
    gen = cg.copy_generators(cg.polyhedron_from_matrix(cg.matrix_from_array(rows, rep_type=cg.RepType.INEQUALITY)))
    assert all(r[0] == 1 for r in gen.array)
    PV = [[Fraction(v) for v in r[1:]] for r in gen.array]
    LV = L_vertices(n)
    HL = cg.copy_inequalities(cg.polyhedron_from_matrix(
        cg.matrix_from_array([[1] + list(map(int, v[1:])) for v in LV], rep_type=cg.RepType.GENERATOR)))
    facL = [[Fraction(v) for v in r] for r in HL.array]
    slacks = [min(f[0] + sum(fi * vi for fi, vi in zip(f[1:], v)) for f in facL) for v in PV]
    inL = sum(1 for s in slacks if s >= 0)
    # which P_2 vertices are L_2 vertices?
    Lset = {tuple(Fraction(int(x)) for x in v[1:]) for v in LV}
    vert_of_L = sum(1 for v in PV if tuple(v) in Lset)
    print(f'P_2: {len(rows)} inequalities, {len(PV)} vertices; vertices inside L_2: {inL}/{len(PV)}; '
          f'of which L_2 vertices: {vert_of_L}; min slack {min(slacks)}')
    json.dump({'n_ineq': len(rows), 'n_vertices': len(PV), 'inside_L2': inL, 'min_slack': str(min(slacks)),
               'vertices': [[str(x) for x in v] for v in PV]}, open('P2_vertices.json', 'w'))
    return inL == len(PV)


if __name__ == '__main__':
    print('EB_2 ⊆ P_2 ⊆ L_2 :', main())
