"""Budgeted AM-GM certificate for Delta >= 0 via an LP, then exact rational rounding and exact check.

Certificate: rational t_j >= 0 for midpoint triples (m_j; a_j, b_j) with a_j + b_j = 2 m_j such that
    R := Delta - sum_j t_j (x^{a_j} + x^{b_j} - 2 x^{m_j})
has all coefficients >= 0. Each bracket is >= 0 on the positive orthant (AM-GM), so Delta >= R >= 0.
If R keeps some positive coefficient, Delta > 0 strictly on the open orthant.
usage: lp_cert.py term.bin pairs.bin cert.npz
"""
import sys, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from fractions import Fraction
from poly import load


def exact_check(c, tr, tf):
    R = [Fraction(int(x)) for x in c]
    for j, v in tf.items():
        m, a, b = tr[j]
        R[a] -= v; R[b] -= v; R[m] += 2 * v
    return sum(1 for x in R if x < 0), sum(1 for x in R if x > 0)


def build(c, tr):
    neg = np.flatnonzero(c < 0); pos = np.flatnonzero(c > 0)
    nrow = np.full(len(c), -1); nrow[neg] = np.arange(len(neg))
    prow = np.full(len(c), -1); prow[pos] = len(neg) + np.arange(len(pos))
    J = len(tr)
    rows = np.concatenate([nrow[tr[:, 0]], prow[tr[:, 1]], prow[tr[:, 2]]])
    cols = np.concatenate([np.arange(J)] * 3)
    vals = np.concatenate([np.full(J, -2.0), np.ones(J), np.ones(J)])
    assert (rows >= 0).all()
    return sp.csr_matrix((vals, (rows, cols)), shape=(len(neg) + len(pos), J)), neg, pos


def main(tb, pb, outp, slack=1e-3, Q=1 << 20):
    k, codes, c = load(tb)
    tr = np.fromfile(pb, dtype=np.int64).reshape(-1, 3)
    A, neg, pos = build(c, tr)
    for sl in (0.0, slack):
        bub = np.concatenate([c[neg].astype(float), c[pos].astype(float) * (1 - sl)])
        res = linprog(np.ones(A.shape[1]), A_ub=A, b_ub=bub, bounds=(0, None), method='highs-ds')
        print('LP slack', sl, 'status', res.status, res.message)
        if res.status != 0:
            continue
        t = res.x
        for den in (10**3, 10**6, None):
            if den is None:
                tf = {j: Fraction(int(np.ceil(t[j] * Q)), Q) for j in np.flatnonzero(t > 1e-12)}
            else:
                tf = {j: Fraction(float(t[j])).limit_denominator(den) for j in np.flatnonzero(t > 1e-12)}
            tf = {j: v for j, v in tf.items() if v > 0}
            bad, good = exact_check(c, tr, tf)
            print('  rounding', den, 'pairs used', len(tf), 'neg residual', bad, 'pos residual', good)
            if bad == 0:
                js = sorted(tf)
                np.savez_compressed(outp, triples=tr[js],
                                    num=np.array([str(tf[j].numerator) for j in js]),
                                    den=np.array([str(tf[j].denominator) for j in js]))
                return True
    return False


if __name__ == '__main__':
    ok = main(*sys.argv[1:4])
    print('CERTIFIED' if ok else 'FAILED')
