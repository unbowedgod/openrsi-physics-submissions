"""R1 solve for PC-1325: higher-degree version of the tracker #327 family, well conditioned.

f(ar) = (pi a / (3r)) * sum_j c_j H_{2j}(r),  fhat(k) = 8 pi^2 k^-4 F(sinc^2(a k)),  F(u) = sum_j c_j u^j
Bound: B >= L = pi a A - (8 pi^2 a^4 / 9) C,  A = -sum c_j M_{2j},  C = sum binom(j,2) c_j   (#327 eqs. 8-12)
Variables: Bernstein coefficients beta of F (degree J).  F <= 1 on [0,1] <= beta_j <= 1 (after elevation to degree D).
F(1)=F'(1)=0 <=> beta_J = beta_{J-1} = 0.  Real space: G(r) = sum_j c_j H_{2j}(r) >= 0 sampled, rows normalised.
H_n and M_n from #327 eqs. (9), (10), evaluated in arb ball arithmetic (high precision) then rounded.
"""
import sys, json, time, math
from fractions import Fraction as Fr
import numpy as np
import flint
from scipy.optimize import linprog


def M_exact(n):
    s = sum((-1)**p * math.comb(n, p) * Fr(n - 2 * p)**(n + 1) for p in range(n // 2))
    return Fr(2, 2**(n - 1) * math.factorial(n + 1)) * s


def bern_to_mono(J):
    """T[l][j]: monomial coeff l of Bernstein basis poly j (degree J), exact ints."""
    T = [[0] * (J + 1) for _ in range(J + 1)]
    for j in range(J + 1):
        for l in range(j, J + 1):
            T[l][j] = math.comb(J, j) * math.comb(J - j, l - j) * (-1)**(l - j)
    return T


def H_arb(n, r):
    s = flint.arb(0)
    for p in range(n // 2):
        t = n - 2 * p - r
        if t > 0:
            s += (-1)**p * math.comb(n, p) * t**(n + 2)
    return 6 * s / (2**(n - 1) * math.factorial(n + 2))


def build(J, D, rpts_per_unit=24, prec=None):
    flint.ctx.prec = prec or (12 * J + 200)
    T = bern_to_mono(J)
    Ms = [Fr(0)] + [M_exact(2 * l) for l in range(1, J + 1)]
    # objective pieces in beta: A = -sum_l c_l M_{2l}, C = sum_l binom(l,2) c_l, c = T beta
    Avec = [-sum(T[l][j] * Ms[l] for l in range(J + 1)) for j in range(J + 1)]
    Cvec = [sum(T[l][j] * math.comb(l, 2) for l in range(J + 1)) for j in range(J + 1)]
    # real-space rows
    rs = [Fr(i, rpts_per_unit) for i in range(1, 2 * J * rpts_per_unit)]
    rows = []
    for r in rs:
        ra = flint.arb(r.numerator) / r.denominator
        Hs = [flint.arb(0)] + [H_arb(2 * l, ra) for l in range(1, J + 1)]
        row = []
        for j in range(J + 1):
            v = flint.arb(0)
            for l in range(j, J + 1):
                if T[l][j]:
                    v += T[l][j] * Hs[l]
            row.append(float(v.mid()))
        rows.append(row)
    G = np.array(rows)
    href = np.array([float(H_arb(2 * J, flint.arb(r.numerator) / r.denominator).mid()) for r in rs])
    # degree elevation J -> D: beta^(D)_k = sum_j beta_j C(J,j)C(D-J,k-j)/C(D,k)
    E = np.zeros((D + 1, J + 1))
    for k in range(D + 1):
        for j in range(max(0, k - (D - J)), min(J, k) + 1):
            E[k, j] = math.comb(J, j) * math.comb(D - J, k - j) / math.comb(D, k)
    return dict(J=J, D=D, T=T, Avec=Avec, Cvec=Cvec, G=G, rs=rs, E=E, href=href)


def solve(d, a, rel_margin=0.0, cJmin=0.0):
    J = d['J']
    Av = np.array([float(x) for x in d['Avec']]); Cv = np.array([float(x) for x in d['Cvec']])
    obj = math.pi * a * Av - 8 * math.pi**2 * a**4 / 9 * Cv
    G = d['G'].copy()
    nrm = np.abs(G).max(axis=1); nrm[nrm == 0] = 1
    Gn = G / nrm[:, None]
    A_ub = np.vstack([-Gn, d['E']])
    mg = d.get('mvec', rel_margin * np.ones(len(G)))
    b_ub = np.concatenate([-mg, np.ones(d['D'] + 1)])
    # leading monomial coefficient c_J = sum_j T[J][j] beta_j >= cJmin
    lead = np.array([float(d['T'][J][j]) for j in range(J + 1)])
    A_ub = np.vstack([A_ub, -lead / np.abs(lead).max()])
    b_ub = np.concatenate([b_ub, [-cJmin]])
    l0 = d.get('l0')
    if l0 is not None:
        Tm = np.array([[float(d['T'][l][j]) for j in range(J + 1)] for l in range(l0, J + 1)])
        Tm = Tm / np.abs(Tm).max(axis=1)[:, None]
        A_ub = np.vstack([A_ub, -Tm]); b_ub = np.concatenate([b_ub, np.zeros(len(Tm))])
        # only keep real-space samples below 2(l0-1) (tail is automatic)
    bounds = [(None, None)] * (J + 1)
    bounds[J] = (0, 0); bounds[J - 1] = (0, 0)
    res = linprog(-obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method='highs', options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
    return res.status, (-res.fun if res.status == 0 else None), (res.x if res.status == 0 else None)


if __name__ == '__main__':
    J = int(sys.argv[1]); D = int(sys.argv[2]) if len(sys.argv) > 2 else 2 * J
    t = time.time()
    d = build(J, D)
    tb = time.time() - t
    from scipy.optimize import minimize_scalar
    grid = np.linspace(0.12, 0.42, 16)
    vals = []
    for a in grid:
        st, val, x = solve(d, a)
        vals.append(val if val is not None else -1)
    i = int(np.argmax(vals))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    r = minimize_scalar(lambda a: -(solve(d, a)[1] or -1), bounds=(lo, hi), method='bounded', options=dict(xatol=2e-4))
    st, val, x = solve(d, r.x)
    best = (float(r.x), val, x)
    print(json.dumps(dict(J=J, D=D, a=round(best[0], 5), bound=best[1], build_s=round(tb, 1), total_s=round(time.time() - t, 1))))
    np.save('beta_J%d.npy' % J, best[2])
