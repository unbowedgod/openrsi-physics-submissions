"""Exact Farkas certificates for the double-Markov extension LP.
Certificate: y >= 0 (rational) on elemental inequalities of the extended ground set, z (rational) on equality
rows, such that  sum_r y_r A_r + sum_e z_e E_e == 0  identically (as linear forms) and  sum_e z_e b_e == 1.
Then any polymatroid g with E g = b would give 0 = y.Ag + z.b >= 1: contradiction."""
import json, sys
from fractions import Fraction as F
from pm import *
from dmlp import build_rows, farkas


def exact_solve(cols, rhs_index_count, eqs):
    """Solve sum_j x_j cols[j] = target exactly. cols: list of dict row->Fraction; target dict."""
    raise NotImplementedError


def rational_certificate(h, insts, n=5, tol=1e-9):
    out = farkas(h, insts, n)
    if out is None:
        return None
    m, el, rows_eq, y, z = out
    supp_y = [i for i, v in enumerate(y) if v > tol]
    supp_z = [i for i, v in enumerate(z) if abs(v) > tol]
    # unknowns: y_i (i in supp_y), z_e (e in supp_z). equations: per mask coordinate, and b.z = 1
    unk = [('y', i) for i in supp_y] + [('z', e) for e in supp_z]
    coords = sorted({T for i in supp_y for T in el[i][1]} | {T for e in supp_z for T in rows_eq[e][0]})
    rows = []
    for T in coords:
        r = [F(el[i][1].get(T, 0)) if t == 'y' else F(rows_eq[i][0].get(T, 0)) for t, i in unk]
        rows.append(r + [F(0)])
    rows.append([F(0)] * len(supp_y) + [F(rows_eq[e][1]) for e in supp_z] + [F(1)])
    # Gaussian elimination (exact)
    M = [r[:] for r in rows]; nv = len(unk); piv_cols = []; rr = 0
    for c in range(nv):
        p = next((i for i in range(rr, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[rr], M[p] = M[p], M[rr]
        pv = M[rr][c]; M[rr] = [v / pv for v in M[rr]]
        for i in range(len(M)):
            if i != rr and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f * b for a, b in zip(M[i], M[rr])]
        piv_cols.append(c); rr += 1
    assert all(M[i][-1] == 0 for i in range(rr, len(M))), 'inconsistent'
    x = [F(0)] * nv
    # free variables: set to rounded float value then re-solve pivots
    free = [c for c in range(nv) if c not in piv_cols]
    flo = [y[i] if t == 'y' else z[i] for t, i in unk]
    for c in free:
        x[c] = F(flo[c]).limit_denominator(1000)
    for r_i, c in enumerate(piv_cols):
        x[c] = M[r_i][-1] - sum(M[r_i][f] * x[f] for f in free)
    cert = {'m': m, 'insts': insts, 'y': {}, 'z': {}}
    for (t, i), v in zip(unk, x):
        if v == 0:
            continue
        if t == 'y':
            cert['y'][i] = v
        else:
            cert['z'][i] = v
    return cert, el, rows_eq


def verify(h, cert, n=5):
    """Independent exact verification from scratch (rebuilds rows)."""
    m, rows_eq = build_rows(h, cert['insts'], n)
    el = elemental(m)
    assert m == cert['m']
    acc = {}
    for i, v in cert['y'].items():
        assert v >= 0, 'negative y'
        for T, c in el[i][1].items():
            acc[T] = acc.get(T, 0) + v * c
    zb = F(0)
    for e, v in cert['z'].items():
        d, rhs = rows_eq[e]
        for T, c in d.items():
            acc[T] = acc.get(T, 0) + v * c
        zb += v * rhs
    assert all(val == 0 for val in acc.values()), 'identity fails'
    assert zb == 1, 'b.z != 1'
    return True


if __name__ == '__main__':
    R = load_rays()
    from dmlp import dm_instances, nontrivial
    res = {}
    for k, (A, B, C, D) in [(333, (16, 2, 12, 0)), (419, (2, 1, 24, 0)), (612, (4, 1, 18, 0)), (874, (2, 1, 24, 0))]:
        h = vec_to_h(R[k])
        cert, el, rows_eq = rational_certificate(h, [(A, B, C, D)])
        ok = verify(h, cert)
        print(k, 'inst', [name(s) for s in (A, B, C, D)], 'verified', ok, '#y', len(cert['y']), '#z', len(cert['z']),
              'denoms', sorted({v.denominator for v in list(cert['y'].values()) + list(cert['z'].values())})[-3:])
        res[k] = {'inst': [A, B, C, D],
                  'y': {str(i): str(v) for i, v in cert['y'].items()},
                  'z': {str(i): str(v) for i, v in cert['z'].items()}}
    json.dump(res, open(sys.argv[1] if len(sys.argv) > 1 else '../certs_dm.json', 'w'), indent=1)
