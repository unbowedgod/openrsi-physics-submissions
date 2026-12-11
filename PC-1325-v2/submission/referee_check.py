"""Referee's independent checker for the PC-1325 certificate (written by the red-team referee, not the solver).

Different routes from submission/certify.py:
  * Python Fractions + sympy only for the exact parts (no python-flint).
  * Bernstein -> monomial conversion re-derived; F(1)=F'(1)=0 checked from the monomial form.
  * Fourier side: 1 - F(u) >= 0 on [0,1] by EXACT real-root isolation (sympy, continued-fraction method),
    not by degree elevation.
  * Real space: each piece G_m(t) = G(2m + t), t in [0,2], built directly in the local variable t
    (no composition, no suffix sums), then exact real-root isolation on [0,2] + exact sign tests.
  * Closed-form cross-checks of eq. (9)/(10) of #327: H_n(0) = E W^2 = n, H_n'(0) = -3 M_n,
    int_0^inf s H_n(s) ds = E W^4 / 20 = (5n^2 - 2n)/60, all exact; C^3 continuity at the knots.
  * Exact identity int_0^{2J} s G(s) ds = 2C/3 (real-space integral of f == fhat(0) from the Fourier side).
  * L with mpmath at 60 digits; f(0) by a Fourier-side quadrature in float64 using the Bernstein form.
  * Dense high-precision grid of G (mpmath, 120 digits) and of F.
  * B_BCC by Jacobi theta functions + numerical quadrature (different from the closed-form Ewald sums).
Usage: python -I referee_check.py <certificate.json>

Copied from the v1 referee's redteam_check.py (PC-1325 referee report, verdict SOUND) and adapted only for the
degree: the report line 'monomial_signs_l>=27' (the last four monomial coefficients c_27..c_30 at J = 30) now
reports the last four for any J ('monomial_coeffs_l>=J-3'), and stage timings are printed to stderr. Every
check, tolerance and precision is unchanged (the grid runs at 450 digits, as in the original).
"""
import sys, json, math, time
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp

_T0 = time.time()


def log(msg):
    print(f'[{time.time() - _T0:8.1f} s] {msg}', file=sys.stderr, flush=True)


def load(path):
    c = json.load(open(path))
    J = c['J']
    beta = [Fr(b) for b in c['beta']]
    a = Fr(c['a'])
    assert len(beta) == J + 1
    return J, a, beta


def bern_to_mono(beta):
    # B_{j,J}(u) = C(J,j) u^j (1-u)^(J-j) = sum_i C(J,j) C(J-j,i) (-1)^i u^(j+i)
    J = len(beta) - 1
    c = [Fr(0)] * (J + 1)
    for j, b in enumerate(beta):
        if b == 0:
            continue
        for i in range(J - j + 1):
            c[j + i] += b * math.comb(J, j) * math.comb(J - j, i) * (-1) ** i
    return c


def Mn(n):
    return Fr(2, 2 ** (n - 1) * math.factorial(n + 1)) * sum((-1) ** p * math.comb(n, p) * (n - 2 * p) ** (n + 1)
                                                            for p in range(n // 2))


def H_terms(n):
    """H_n(r) = sum over knots kappa of w * (kappa - r)_+^(n+2); returns list of (kappa, w)."""
    k = Fr(6, 2 ** (n - 1) * math.factorial(n + 2))
    return [(n - 2 * p, k * (-1) ** p * math.comb(n, p)) for p in range(n // 2)]


t = sp.symbols('t')


def piece_poly(c, m):
    """Exact sympy Poly of G(2m + t) over QQ, t in [0, 2]."""
    J = len(c) - 1
    coeffs = {}
    for l in range(1, J + 1):
        if c[l] == 0:
            continue
        n = 2 * l
        for kap, w in H_terms(n):
            if kap < 2 * m + 2:      # (kap - r)_+ = 0 for r >= 2m >= kap
                continue
            A = kap - 2 * m          # (A - t)^(n+2), A >= 2
            N = n + 2
            for i in range(N + 1):
                coeffs[i] = coeffs.get(i, Fr(0)) + c[l] * w * math.comb(N, i) * A ** (N - i) * (-1) ** i
    deg = max((i for i, v in coeffs.items() if v != 0), default=0)
    return sp.Poly([sp.Rational(coeffs.get(i, Fr(0)).numerator, coeffs.get(i, Fr(0)).denominator)
                    for i in range(deg, -1, -1)], t, domain='QQ')


def nonneg_on(P, lo, hi):
    """Exact: P >= 0 on [lo, hi] (rationals). Isolate all real roots in [lo,hi], test sign in every gap."""
    lo, hi = sp.Rational(lo), sp.Rational(hi)
    if P.is_zero:
        return True, []
    ivs = P.intervals(inf=lo, sup=hi)          # [((a,b), mult)], exact, disjoint
    pts = sorted(ivs, key=lambda x: x[0][0])
    tests = [lo, hi]
    edges = [lo] + [x for (iv, _) in pts for x in iv] + [hi]
    # gaps between consecutive isolating intervals
    for i in range(0, len(edges) - 1, 2):
        A, B = edges[i], edges[i + 1]
        if A < B:
            tests.append((A + B) / 2)
    # also points just inside each isolating interval's ends are in gaps already; evaluate
    bad = [x for x in tests if P.eval(x) < 0]
    roots = [((float(iv[0]), float(iv[1])), mult) for (iv, mult) in pts]
    # a sign change across a root of odd multiplicity strictly inside (lo,hi) means negativity somewhere
    odd_inside = [r for (iv, mult), r in zip(pts, roots) if mult % 2 == 1 and iv[0] > lo and iv[1] < hi
                  and not (iv[0] == iv[1])]
    exact_inside = [r for (iv, mult), r in zip(pts, roots) if iv[0] == iv[1] and lo < iv[0] < hi and mult % 2 == 1]
    ok = not bad and not odd_inside and not exact_inside
    return ok, roots


def main(path):
    T0 = time.time()
    out = {}
    J, a, beta = load(path)
    c = bern_to_mono(beta)
    F1 = sum(c); Fp1 = sum(l * v for l, v in enumerate(c)); Fpp1 = sum(l * (l - 1) * v for l, v in enumerate(c))
    out['F(1)'] = str(F1); out["F'(1)"] = str(Fp1)
    assert F1 == 0 and Fp1 == 0
    C = Fpp1 / 2
    assert C == sum(v * math.comb(l, 2) for l, v in enumerate(c))
    out['c0'] = float(c[0]); out['cJ_positive'] = c[J] > 0
    out['monomial_coeff_absmax'] = float(max(abs(v) for v in c))
    out['monomial_coeffs_l>=J-3'] = [float(v) for v in c[J - 3:]]

    log(f'loaded J={J}; Fourier-side root isolation')
    # ---- Fourier side: 1 - F >= 0 on [0,1], exact root isolation
    u = sp.symbols('u')
    onemF = sp.Poly([sp.Rational(v.numerator, v.denominator) for v in reversed([Fr(1) - c[0]] + [-v for v in c[1:]])], u, domain='QQ')
    okF, rootsF = nonneg_on(onemF, 0, 1)
    out['fourier_1-F_nonneg_exact'] = okF
    out['fourier_1-F_roots_in_[0,1]'] = rootsF
    out['F(0)=c0'] = str(c[0])

    log(f'Fourier side done: nonneg={okF}; H_n identities')
    # ---- closed-form identities for H_n, M_n (exact)
    for n in range(2, 2 * J + 1, 2):
        terms = H_terms(n)
        N = n + 2
        H0 = sum(w * Fr(kap) ** N for kap, w in terms)
        H1 = sum(-N * w * Fr(kap) ** (N - 1) for kap, w in terms)
        # int_0^inf s (kap - s)_+^N ds = kap^(N+2) / ((N+1)(N+2))
        S1 = sum(w * Fr(kap) ** (N + 2) / ((N + 1) * (N + 2)) for kap, w in terms)
        assert H0 == n, ('H_n(0)', n)
        assert H1 == -3 * Mn(n), ("H_n'(0)", n)
        assert S1 == Fr(5 * n * n - 2 * n, 60), ('int s H_n', n)
    out['H_identities_n=2..2J'] = 'pass (H_n(0)=n, H_n\'(0)=-3M_n, int s H_n = E W^4/20)'
    assert Mn(2) == Fr(4, 3) and Mn(4) == Fr(28, 15)

    log('identities done; real-space pieces')
    # ---- real space: pieces in local variable, exact root isolation
    pieces = []
    t1 = time.time()
    piece_report = []
    all_ok = True
    for m in range(J):
        P = piece_poly(c, m)
        ok, roots = nonneg_on(P, 0, 2)
        pieces.append(P)
        log(f'piece {m}/{J - 1}: ok={ok} roots={roots}')
        piece_report.append(dict(m=m, ok=ok, roots_in_piece=roots))
        all_ok &= ok
    out['real_space_nonneg_exact_all_pieces'] = all_ok
    out['real_space_pieces_with_roots'] = [p for p in piece_report if p['roots_in_piece']]
    out['real_space_failures'] = [p for p in piece_report if not p['ok']]
    out['real_space_time_s'] = round(time.time() - t1, 1)
    # C^3 continuity at the knots (consistency of the piecewise construction); G(0)=0, G(2J)=0
    for m in range(J - 1):
        Pm, Pn = pieces[m], pieces[m + 1]
        for d in range(4):
            assert Pm.diff((t, d)).eval(2) == Pn.diff((t, d)).eval(0) if d else Pm.eval(2) == Pn.eval(0), ('cont', m, d)
    assert pieces[0].eval(0) == 0 and pieces[-1].eval(2) == 0
    out['continuity_C3_at_knots'] = 'pass'
    # f(0) consistency: G'(0) = 3A
    A = -sum(c[l] * Mn(2 * l) for l in range(1, J + 1))
    assert sp.Rational(3 * A.numerator, A.denominator) == pieces[0].diff(t).eval(0)
    out["G'(0)=3A"] = 'pass'
    # exact: int_0^{2J} s G(s) ds = 2C/3
    I = sp.Rational(0)
    for m, P in enumerate(pieces):
        Q = (P * sp.Poly(t + 2 * m, t)).integrate()
        I += Q.eval(2) - Q.eval(0)
    assert I == sp.Rational(2 * C.numerator, 3 * C.denominator)
    out['int s G(s) ds = 2C/3 (real-space int f == Fourier fhat(0))'] = 'pass'

    log('continuity, G\'(0)=3A and int s G = 2C/3 done; L')
    # ---- L at 60 digits
    mp.mp.dps = 60
    am = mp.mpf(a.numerator) / a.denominator
    Am = mp.mpf(A.numerator) / A.denominator
    Cm = mp.mpf(C.numerator) / C.denominator
    L = mp.pi * am * Am - 8 * mp.pi ** 2 * am ** 4 / 9 * Cm
    out['A'] = mp.nstr(Am, 25); out['C'] = mp.nstr(Cm, 25); out['L'] = mp.nstr(L, 40)

    log('L done; dense grid')
    # ---- dense high-precision grid of G (120 digits) on [0, 2J]
    mp.mp.dps = 450   # 120 digits is not enough in the far tail (cancellation in (2-t)^62 expansions)
    gmin = []
    NPT = 4000
    for m, P in enumerate(pieces):
        co = [mp.mpf(sp.Rational(x).p) / sp.Rational(x).q for x in P.all_coeffs()]
        best = None
        for i in range(NPT + 1):
            tt = mp.mpf(2) * i / NPT
            v = mp.polyval(co, tt)
            s = 2 * m + tt
            fval = mp.pi * am / (3 * s) * v if s > 0 else mp.pi * am * Am
            if best is None or fval < best[0]:
                best = (fval, float(s), i)
        # exact re-evaluation of G at the grid argmin (rational point), to rule out rounding artefacts
        Gex = P.eval(sp.Rational(2 * best[2], NPT))
        log(f'grid piece {m}/{J - 1}')
        gmin.append(dict(m=m, f_min=mp.nstr(best[0], 6), at_s=best[1], G_exact_at_argmin_sign=int(sp.sign(Gex)),
                         G_exact_at_argmin=mp.nstr(mp.mpf(Gex.p) / Gex.q, 6)))
    out['grid_points'] = J * (NPT + 1)
    out['grid_f_min_per_piece'] = gmin
    out['grid_f_any_negative'] = any(mp.mpf(g['f_min']) < 0 for g in gmin)
    out['grid_G_exact_at_argmins_all_nonneg'] = all(g['G_exact_at_argmin_sign'] >= 0 for g in gmin)

    log('grid of G done; grid of F')
    # ---- dense grid of F
    mp.mp.dps = 60
    cm = [mp.mpf(v.numerator) / v.denominator for v in c]
    Fmax = max(mp.polyval(cm[::-1], mp.mpf(i) / 100000) for i in range(100001))
    out['F_max_grid_100001'] = mp.nstr(Fmax, 20)

    log('grid of F done; f(0) from the Fourier side')
    # ---- f(0) from the Fourier side (float64, Bernstein form, Gauss-Legendre on [k pi, (k+1) pi])
    import numpy as np
    xg, wg = np.polynomial.legendre.leggauss(40)
    bf = np.array([float(b) for b in beta]); binom = np.array([math.comb(J, j) for j in range(J + 1)], float)
    jj = np.arange(J + 1)

    def Fsinc2(z):
        s = np.sin(z)
        u = (s / z) ** 2
        small = z < 1e-2
        zs = z[small]
        zms = zs ** 3 / 6 - zs ** 5 / 120 + zs ** 7 / 5040 - zs ** 9 / 362880
        omu = np.empty_like(z)
        omu[~small] = 1 - u[~small]
        omu[small] = zms * (2 * zs - zms) / zs ** 2
        return (binom * bf * u[:, None] ** jj * omu[:, None] ** (J - jj)).sum(1)

    Z = 4000 * math.pi
    tot = 0.0
    for k in range(4000):
        lo, hi = k * math.pi, (k + 1) * math.pi
        z = (hi - lo) / 2 * xg + (hi + lo) / 2
        tot += (hi - lo) / 2 * np.sum(wg * Fsinc2(z) / z ** 2)
    F0 = float(c[0]); F1d0 = float(c[1])
    tot += F0 / Z + F1d0 / (6 * Z ** 3)
    f0_fourier = 4 * float(a) * tot
    intf = 8 * math.pi ** 2 * float(a) ** 4 / 9 * float(C)
    out['f0_fourier_float64'] = f0_fourier
    out['f0_closed_piA'] = float(mp.pi * am * Am)
    out['L_fourier_float64'] = f0_fourier - intf

    log('f(0) done; B_BCC by theta functions')
    # ---- B_BCC via Jacobi theta functions: B = Z_FCC(4)/(2 pi^2), Z = int_0^inf t (Theta(t) - 1) dt
    mp.mp.dps = 30
    s2 = mp.mpf(2) ** (-mp.mpf(2) / 3)      # FCC = 2^(-1/3) D3, squared scale

    def theta_D3(tau):   # sum_{m in D3} exp(-tau |m|^2)
        if tau > 1:
            q = mp.exp(-tau)
            return (mp.jtheta(3, 0, q) ** 3 + mp.jtheta(4, 0, q) ** 3) / 2
        qq = mp.exp(-mp.pi ** 2 / tau)
        return (mp.pi / tau) ** mp.mpf(1.5) * (mp.jtheta(3, 0, qq) ** 3 + mp.jtheta(2, 0, qq) ** 3) / 2

    integrand = lambda tt: tt * (theta_D3(tt * s2) - 1)
    Zfcc = mp.quad(integrand, [0, mp.mpf(1) / 8, mp.mpf(1) / 2, 1, 2, 4, 8, 16, 32, mp.inf])
    out['B_BCC_theta'] = mp.nstr(Zfcc / (2 * mp.pi ** 2), 15)
    out['L_over_BBCC_true'] = mp.nstr(L / (Zfcc / (2 * mp.pi ** 2)), 12)
    out['L_over_U(0.80865104)'] = mp.nstr(L / mp.mpf('0.80865104'), 12)
    out['total_time_s'] = round(time.time() - T0, 1)
    print(json.dumps(out, indent=1, default=str))


if __name__ == '__main__':
    main(sys.argv[1])
