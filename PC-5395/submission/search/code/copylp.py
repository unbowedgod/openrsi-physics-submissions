"""Single-step copy lemma (polymatroid self-adhesivity, Matus) LP for a 5-polymatroid h.

For L subset of N={0..4}: ground set N u M, M = copy of N\\L (indices 5..).
Look for a polymatroid g on N u M with
   g|N = h,  g o phi = h on subsets of L u M,  I(N\\L ; M | L) = 0.
Infeasible  =>  h is not self-adhesive at L  =>  no multiple of h is almost entropic.
Farkas certificate: y >= 0 on elemental rows, z free on equality rows with
   A^T y + E^T z = 0  and  b^T z = 1.
"""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix
from itertools import combinations
from pm import elemental


def build(h, L, n=5):
    rest = [i for i in range(n) if not (L >> i & 1)]
    m = n + len(rest)
    phi = {i: i for i in range(n) if L >> i & 1}
    for t, i in enumerate(rest):
        phi[i] = n + t
    def phimask(S):
        out = 0
        for i in range(n):
            if S >> i & 1:
                out |= 1 << phi[i]
        return out
    dim = (1 << m) - 1  # coordinates for masks 1..2^m-1 -> index mask-1
    A_rows = elemental(m)
    # equality rows: (coeff dict, rhs)
    E = []
    seen = {}
    for S in range(1, 1 << n):
        for T in (S, phimask(S)):
            if T in seen:
                assert seen[T] == h[S]
                continue
            seen[T] = h[S]
            E.append(({T: 1}, h[S], ('fix', T)))
    Nm = (1 << n) - 1
    Mm = phimask(Nm)
    d = {}
    for T, c in ((Nm, 1), (Mm, 1), (Nm | Mm, -1), (L, -1)):
        if T:
            d[T] = d.get(T, 0) + c
    E.append((d, 0, ('modular',)))
    return m, A_rows, E


def to_mat(rows, m):
    M = lil_matrix((len(rows), (1 << m) - 1))
    for r, d in enumerate(rows):
        for T, c in d.items():
            M[r, T - 1] = c
    return csr_matrix(M)


def primal_feasible(h, L, n=5):
    m, A_rows, E = build(h, L, n)
    A = to_mat([d for _, d in A_rows], m)
    Em = to_mat([d for d, _, _ in E], m)
    b = np.array([r for _, r, _ in E], float)
    res = linprog(np.zeros((1 << m) - 1), A_ub=-A, b_ub=np.zeros(A.shape[0]),
                  A_eq=Em, b_eq=b, bounds=(None, None), method='highs')
    return res.status  # 0 feasible, 2 infeasible


def farkas(h, L, n=5):
    """Find y>=0, z with A^T y + E^T z = 0, b^T z = 1, minimizing sum y (sparse-ish)."""
    m, A_rows, E = build(h, L, n)
    A = to_mat([d for _, d in A_rows], m)
    Em = to_mat([d for d, _, _ in E], m)
    b = np.array([r for _, r, _ in E], float)
    na, ne = A.shape[0], Em.shape[0]
    from scipy.sparse import hstack, vstack
    top = hstack([A.T, Em.T])
    bot = csr_matrix(np.concatenate([np.zeros(na), b])[None, :])
    Aeq = vstack([top, bot]).tocsr()
    beq = np.zeros(Aeq.shape[0]); beq[-1] = 1
    c = np.concatenate([np.ones(na), np.zeros(ne)])
    bounds = [(0, None)] * na + [(None, None)] * ne
    res = linprog(c, A_eq=Aeq, b_eq=beq, bounds=bounds, method='highs')
    if res.status != 0:
        return None
    return m, A_rows, E, res.x[:na], res.x[na:]
