"""Exact (rational) LP certificates over polymatroid systems.
System: ground size m; elemental rows A (A g >= 0); equality rows (d, rhs) (E g = b).
 - infeasibility certificate: y >= 0, z with  A^T y + E^T z == 0 (as linear forms), b.z == 1.
 - upper-bound-zero certificate for a linear form T:  y >= 0, z with  T + A^T y + E^T z == 0, b.z == 0
   => for feasible g: T(g) = -y.Ag - z.b = -y.Ag <= 0.
Float LP (HiGHS) picks the support; exact Gaussian elimination over Q on that support gives the certificate;
verify_* rebuilds everything from scratch with Fractions."""
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix, hstack, vstack
from pm import elemental


def mat(rows, m):
    M = lil_matrix((len(rows), (1 << m) - 1))
    for r, d in enumerate(rows):
        for T, c in d.items():
            if T and c:
                M[r, T - 1] += c
    return csr_matrix(M)


def _float_cert(m, eqs, T=None):
    el = elemental(m)
    A = mat([d for _, d in el], m)
    E = mat([d for d, _ in eqs], m)
    b = np.array([r for _, r in eqs], float)
    na, ne = A.shape[0], E.shape[0]
    t = np.zeros((1 << m) - 1)
    if T:
        for k, v in T.items():
            t[k - 1] += v
    Aeq = vstack([hstack([A.T, E.T]), csr_matrix(np.concatenate([np.zeros(na), b])[None, :])]).tocsr()
    beq = np.concatenate([-t, [0.0 if T else 1.0]])
    c = np.concatenate([np.ones(na), np.zeros(ne)])
    res = linprog(c, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * na + [(None, None)] * ne, method='highs')
    if res.status != 0:
        return None
    return el, res.x[:na], res.x[na:]


def _exact(m, eqs, el, y, z, T, tol=1e-9):
    sy = [i for i, v in enumerate(y) if v > tol]
    sz = [i for i, v in enumerate(z) if abs(v) > tol]
    unk = [('y', i) for i in sy] + [('z', e) for e in sz]
    coords = sorted({k for i in sy for k in el[i][1]} | {k for e in sz for k in eqs[e][0]} | set((T or {}).keys()))
    rows = []
    for k in coords:
        rows.append([Fr(el[i][1].get(k, 0)) if t == 'y' else Fr(eqs[i][0].get(k, 0)) for t, i in unk]
                    + [Fr(-(T or {}).get(k, 0))])
    rows.append([Fr(0)] * len(sy) + [Fr(eqs[e][1]) for e in sz] + [Fr(0 if T else 1)])
    M = rows; nv = len(unk); piv = []; r = 0
    for c in range(nv):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]; M[r] = [v / pv for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f * bb for a, bb in zip(M[i], M[r])]
        piv.append(c); r += 1
    if any(M[i][-1] != 0 for i in range(r, len(M))):
        return None
    fl = [y[i] if t == 'y' else z[i] for t, i in unk]
    x = [Fr(0)] * nv
    free = [c for c in range(nv) if c not in piv]
    for c in free:
        x[c] = Fr(fl[c]).limit_denominator(10000)
    for ri, c in enumerate(piv):
        x[c] = M[ri][-1] - sum(M[ri][f] * x[f] for f in free)
    cy = {i: v for (t, i), v in zip(unk, x) if t == 'y' and v != 0}
    cz = {i: v for (t, i), v in zip(unk, x) if t == 'z' and v != 0}
    if any(v < 0 for v in cy.values()):
        return None
    return {'y': cy, 'z': cz}


def certify(m, eqs, T=None):
    f = _float_cert(m, eqs, T)
    if f is None:
        return None
    el, y, z = f
    return _exact(m, eqs, el, y, z, T)


def verify(m, eqs, cert, T=None):
    el = elemental(m)
    acc = {}
    for k, v in (T or {}).items():
        acc[k] = acc.get(k, 0) + Fr(v)
    for i, v in cert['y'].items():
        assert Fr(v) >= 0
        for k, c in el[int(i)][1].items():
            acc[k] = acc.get(k, 0) + Fr(v) * c
    zb = Fr(0)
    for e, v in cert['z'].items():
        d, rhs = eqs[int(e)]
        for k, c in d.items():
            acc[k] = acc.get(k, 0) + Fr(v) * c
        zb += Fr(v) * rhs
    assert all(v == 0 for v in acc.values()), 'identity fails'
    assert zb == (0 if T else 1), 'b.z wrong'
    return True
