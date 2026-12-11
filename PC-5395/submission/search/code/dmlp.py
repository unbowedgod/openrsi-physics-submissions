"""Double-Markov extension LP.
Studeny 2021 (arXiv 2012.04092) Lemma 8: if xi_A _|_ xi_B | xi_C and xi_A _|_ xi_C | xi_B then there is
xi_W, a function of xi_B and of xi_C, with xi_A _|_ xi_BC | xi_W.
Conditional form used here (D may be empty): if A_|_B|CD and A_|_C|BD, apply Lemma 8 to (A, BD, CD)
[A_|_BD|CD <=> A_|_B|CD ; A_|_CD|BD <=> A_|_C|BD]: W function of BD and of CD with A _|_ BCD | W.
For an exact realization xi of h, all such W are functions of xi_N, so they coexist; the entropy vector of
(xi_N, W_1..W_k) is a polymatroid g with g|N = c*h and the constraints below. Infeasible => h not entropic.
"""
import numpy as np
from itertools import combinations, product
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix, hstack, vstack
from pm import elemental, I


def dm_instances(h, n=5):
    """All (A,B,C,D) disjoint, A,B,C nonempty, B<C (unordered B,C), with A_|_B|CD and A_|_C|BD in h."""
    out = set()
    for lab in product(range(5), repeat=n):  # 0 A,1 B,2 C,3 D,4 unused
        m = [0] * 5
        for i, l in enumerate(lab):
            m[l] |= 1 << i
        A, B, C, D = m[:4]
        if not (A and B and C) or B > C:
            continue
        if I(h, A, B, C | D) == 0 and I(h, A, C, B | D) == 0:
            out.add((A, B, C, D))
    return sorted(out)


def nontrivial(h, inst):
    """Skip instances where the lemma is vacuous: if A _|_ BCD | D... we keep all but those where
    I(A;BCD)=0 (W constant works) -- they add nothing."""
    A, B, C, D = inst
    return I(h, A, B | C | D, 0) > 0


def build_rows(h, insts, n=5):
    k = len(insts)
    m = n + k
    rows_eq = []  # (dict, rhs)
    for S in range(1, 1 << n):
        rows_eq.append(({S: 1}, h[S]))
    for t, (A, B, C, D) in enumerate(insts):
        w = 1 << (n + t)
        BD, CD = B | D, C | D
        # H(W|BD)=0 ; H(W|CD)=0 ; I(A;BCD|W)=0
        for X in (BD, CD):
            rows_eq.append(({X | w: 1, X: -1}, 0))
        Y = B | C | D
        d = {}
        for T, c in ((A | w, 1), (Y | w, 1), (A | Y | w, -1), (w, -1)):
            d[T] = d.get(T, 0) + c
        rows_eq.append(({T: c for T, c in d.items() if c}, 0))
    return m, rows_eq


def to_mat(rows, m):
    M = lil_matrix((len(rows), (1 << m) - 1))
    for r, d in enumerate(rows):
        for T, c in d.items():
            if T:
                M[r, T - 1] += c
    return csr_matrix(M)


def feasible(h, insts, n=5, extra_eq=None):
    m, rows_eq = build_rows(h, insts, n)
    if extra_eq:
        rows_eq += extra_eq
    el = elemental(m)
    A = to_mat([d for _, d in el], m)
    E = to_mat([d for d, _ in rows_eq], m)
    b = np.array([r for _, r in rows_eq], float)
    res = linprog(np.zeros((1 << m) - 1), A_ub=-A, b_ub=np.zeros(A.shape[0]), A_eq=E, b_eq=b,
                  bounds=(None, None), method='highs')
    return res.status, m, el, rows_eq


def farkas(h, insts, n=5):
    """y>=0 on elemental rows, z free on equality rows: A^T y + E^T z = 0, b.z = 1, min sum y."""
    m, rows_eq = build_rows(h, insts, n)
    el = elemental(m)
    A = to_mat([d for _, d in el], m)
    E = to_mat([d for d, _ in rows_eq], m)
    b = np.array([r for _, r in rows_eq], float)
    na, ne = A.shape[0], E.shape[0]
    Aeq = vstack([hstack([A.T, E.T]), csr_matrix(np.concatenate([np.zeros(na), b])[None, :])]).tocsr()
    beq = np.zeros(Aeq.shape[0]); beq[-1] = 1
    c = np.concatenate([np.ones(na), np.zeros(ne)])
    res = linprog(c, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * na + [(None, None)] * ne, method='highs')
    if res.status != 0:
        return None
    return m, el, rows_eq, res.x[:na], res.x[na:]
