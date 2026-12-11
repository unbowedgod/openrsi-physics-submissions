"""R1 (final form) for PC-1325: mixed-basis LP for the sinc^2-polynomial certificate family of tracker #327.

F(u) = F_low(u) + sum_{l=l0}^{J} g_l u^l,  F_low = sum_{j=0}^{J'} b_j B_j^{J'}(u),  J' = l0 - 1,  g_l >= 0.
Monomial coefficients c_l = g_l >= 0 for l >= l0  =>  G(r) = sum_l c_l H_{2l}(r) >= 0 on [2(l0-1), 2J] exactly.
Real-space samples on (0, 2(l0-1)) with uniform normalised margin eps.  Fourier: degree-D Bernstein coeffs of F <= 1.
F(1) = F'(1) = 0 as equalities.  Output: exact degree-J Bernstein certificate for certify.py.
"""
import sys, json, math, time
import numpy as np, flint
from fractions import Fraction as Fr
from scipy.optimize import linprog
import lp_sinc


def build(J, l0, D, rpu=32):
    flint.ctx.prec = 12 * J + 200
    Jp = l0 - 1
    Tp = lp_sinc.bern_to_mono(Jp)                      # low part: degree J' Bernstein -> monomial
    Ms = [Fr(0)] + [lp_sinc.M_exact(2 * l) for l in range(1, J + 1)]
    nvar = (Jp + 1) + (J - l0 + 1)
    # monomial coefficient map: c = Cmap @ x  (exact ints)
    Cmap = [[0] * nvar for _ in range(J + 1)]
    for l in range(Jp + 1):
        for j in range(Jp + 1):
            Cmap[l][j] = Tp[l][j]
    for i, l in enumerate(range(l0, J + 1)):
        Cmap[l][Jp + 1 + i] = 1
    Avec = [-sum(Cmap[l][v] * Ms[l] for l in range(J + 1)) for v in range(nvar)]
    Cvec = [sum(Cmap[l][v] * math.comb(l, 2) for l in range(J + 1)) for v in range(nvar)]
    rmax = 2 * (l0 - 1)
    rs = [Fr(i, rpu) for i in range(1, rmax * rpu)]
    rows = []
    for r in rs:
        ra = flint.arb(r.numerator) / r.denominator
        Hs = [flint.arb(0)] + [lp_sinc.H_arb(2 * l, ra) for l in range(1, J + 1)]
        rows.append([float(sum((Cmap[l][v] * Hs[l] for l in range(J + 1) if Cmap[l][v]), flint.arb(0)).mid()) for v in range(nvar)])
    G = np.array(rows)
    # Fourier: Bernstein coefficients at degree D of F, as a matrix on x
    E = np.zeros((D + 1, nvar))
    for k in range(D + 1):
        for j in range(max(0, k - (D - Jp)), min(Jp, k) + 1):
            E[k, j] = math.comb(Jp, j) * math.comb(D - Jp, k - j) / math.comb(D, k)
        for i, l in enumerate(range(l0, J + 1)):
            if k >= l:
                E[k, Jp + 1 + i] = math.comb(k, l) / math.comb(D, l)
    # F(1) = 0, F'(1) = 0
    eq = np.zeros((2, nvar))
    eq[0, Jp] = 1; eq[1, Jp] = Jp; eq[1, Jp - 1] = -Jp
    for i, l in enumerate(range(l0, J + 1)):
        eq[0, Jp + 1 + i] = 1; eq[1, Jp + 1 + i] = l
    return dict(J=J, l0=l0, Jp=Jp, D=D, nvar=nvar, Cmap=Cmap, Avec=Avec, Cvec=Cvec, G=G, rs=rs, E=E, eq=eq)


def solve(d, a, eps):
    Av = np.array([float(x) for x in d['Avec']]); Cv = np.array([float(x) for x in d['Cvec']])
    obj = math.pi * a * Av - 8 * math.pi**2 * a**4 / 9 * Cv
    G = d['G']; nrm = np.abs(G).max(axis=1); nrm[nrm == 0] = 1
    A_ub = np.vstack([-G / nrm[:, None], d['E']])
    b_ub = np.concatenate([-eps * np.ones(len(G)), np.ones(d['D'] + 1)])
    bounds = [(None, None)] * (d['Jp'] + 1) + [(0, None)] * (d['J'] - d['l0'] + 1)
    res = None
    for meth in ('highs', 'highs-ds', 'highs-ipm'):
        res = linprog(-obj, A_ub=A_ub, b_ub=b_ub, A_eq=d['eq'], b_eq=np.zeros(2), bounds=bounds, method=meth,
                      options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
        if res.status == 0:
            break
    return res.status, (-res.fun if res.status == 0 else None), res.x


def to_cert(d, x, a, den=10**30, a_den=10**5):
    J, l0, Jp, D = d['J'], d['l0'], d['Jp'], d['D']
    xq = [Fr(int(round(float(v) * den)), den) for v in x]
    for i in range(Jp + 1, len(xq)):
        xq[i] = max(xq[i], Fr(0))
    g = xq[Jp + 1:]
    sg = sum(g); slg = sum(l * gi for l, gi in zip(range(l0, J + 1), g))
    xq[Jp] = -sg                       # F(1) = b_{J'} + sum g = 0
    xq[Jp - 1] = xq[Jp] + slg / Jp     # F'(1) = J'(b_{J'} - b_{J'-1}) + sum l g_l = 0
    # degree-J Bernstein coefficients of F
    beta = [Fr(0)] * (J + 1)
    for k in range(J + 1):
        s = Fr(0)
        for j in range(max(0, k - (J - Jp)), min(Jp, k) + 1):
            s += xq[j] * math.comb(Jp, j) * math.comb(J - Jp, k - j)
        s /= math.comb(J, k)
        for i, l in enumerate(range(l0, J + 1)):
            if k >= l:
                s += g[i] * Fr(math.comb(k, l), math.comb(J, l))
        beta[k] = s
    assert beta[J] == 0 and beta[J - 1] == 0
    # Fourier: degree-D Bernstein max <= 1, else scale
    mx = max(sum(beta[j] * math.comb(J, j) * math.comb(D - J, k - j) for j in range(max(0, k - (D - J)), min(J, k) + 1)) / math.comb(D, k) for k in range(D + 1))
    if mx > 1:
        lam = Fr(math.floor(den / mx), den)
        beta = [b * lam for b in beta]
    af = Fr(int(round(a * a_den)), a_den)
    return dict(J=J, D=D, a='%d/%d' % (af.numerator, af.denominator), beta=['%d/%d' % (b.numerator, b.denominator) for b in beta],
                l0=l0)


if __name__ == '__main__':
    J, l0, D = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    eps = float(sys.argv[4]); rpu = int(sys.argv[5])
    alist = [float(z) for z in sys.argv[6].split(',')]
    t = time.time()
    d = build(J, l0, D, rpu)
    tb = time.time() - t
    best = None
    for a in alist:
        st, val, x = solve(d, a, eps)
        print(json.dumps(dict(J=J, l0=l0, D=D, eps=eps, a=a, status=int(st), bound=val)), flush=True)
        if val is not None and (best is None or val > best[1]):
            best = (a, val, x)
    cert = to_cert(d, best[2], best[0])
    out = 'cert_J%d_l%d.json' % (J, l0)
    json.dump(cert, open(out, 'w'))
    print(json.dumps(dict(best_a=best[0], best=best[1], build_s=round(tb, 1), total_s=round(time.time() - t, 1), out=out)))
