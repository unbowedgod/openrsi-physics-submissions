"""Exact certifier for a PC-1325 lower-bound certificate (sinc^2-polynomial family of tracker #327).

Input JSON: {"J": int, "D": int, "a": "p/q", "beta": ["p/q", ...]}  (Bernstein coefficients of F, degree J)
Checks, all in exact rational arithmetic (python-flint fmpq / Python ints):
  (F)  beta_J = beta_{J-1} = 0  (F(1) = F'(1) = 0) and every degree-D Bernstein coefficient of F is <= 1,
       hence F(u) <= 1 on [0,1], hence fhat(k) <= 8 pi^2/k^4.
  (R)  G(r) = sum_l c_l H_{2l}(r) >= 0 on [0, 2J] (piecewise polynomial between even integers; Bernstein
       coefficients on adaptively bisected subintervals), hence f >= 0.
  (L)  L = pi a A - (8 pi^2 a^4/9) C with A = -sum c_l M_{2l}, C = sum binom(l,2) c_l, enclosed with arb pi.
Usage: python -I certify.py certificate.json
"""
import sys, json, math
import flint
from flint import fmpq, fmpq_poly


def M_exact(n):
    s = sum((-1)**p * math.comb(n, p) * fmpq(n - 2 * p)**(n + 1) for p in range(n // 2))
    return fmpq(2, 2**(n - 1) * math.factorial(n + 1)) * s


def bern_nonneg(poly):
    """True if all Bernstein coefficients of poly on [0,1] are >= 0 (integer arithmetic)."""
    cs = poly.coeffs()
    D = len(cs) - 1
    if D < 0:
        return True, 0
    den = 1
    for c in cs:
        den = den * c.q // math.gcd(den, c.q)
    P = [int(c.p) * (den // int(c.q)) for c in cs]
    mn = None
    for k in range(D + 1):
        s = 0
        for i in range(k + 1):
            if P[i]:
                s += P[i] * math.comb(D - i, k - i)
        if s < 0:
            return False, k
    return True, None


def check_piece(G, lo, hi, depth, maxdepth, stats):
    """G: fmpq_poly in r. Check G >= 0 on [lo, hi] (fmpq) by Bernstein + bisection."""
    sub = G(fmpq_poly([lo, hi - lo]))
    ok, _ = bern_nonneg(sub)
    stats['checks'] += 1
    if ok:
        return True
    if sub(fmpq(0)) < 0 or sub(fmpq(1)) < 0:
        stats['neg_at'] = str(lo) if sub(fmpq(0)) < 0 else str(hi)
        return False
    if depth >= maxdepth:
        stats['undecided'] = (str(lo), str(hi))
        return False
    mid = (lo + hi) / 2
    return check_piece(G, lo, mid, depth + 1, maxdepth, stats) and check_piece(G, mid, hi, depth + 1, maxdepth, stats)


def main(path, maxdepth=12):
    cert = json.load(open(path))
    J, D = cert['J'], cert['D']
    a = fmpq(*map(int, cert['a'].split('/'))) if '/' in cert['a'] else fmpq(int(cert['a']))
    beta = [fmpq(*map(int, b.split('/'))) if '/' in b else fmpq(int(b)) for b in cert['beta']]
    assert len(beta) == J + 1
    out = {}
    # (F) Fourier side
    assert beta[J] == 0 and beta[J - 1] == 0, 'F(1)=F\'(1)=0 fails'
    elev_max = None
    for k in range(D + 1):
        s = fmpq(0)
        for j in range(max(0, k - (D - J)), min(J, k) + 1):
            s += beta[j] * math.comb(J, j) * math.comb(D - J, k - j)
        s = s / math.comb(D, k)
        elev_max = s if elev_max is None or s > elev_max else elev_max
    assert elev_max <= 1, 'Fourier Bernstein bound fails'
    out['fourier_max_bernstein'] = float(elev_max)
    out['fourier_bernstein_checks'] = D + 1
    # monomial coefficients c_l
    c = [fmpq(0)] * (J + 1)
    for j in range(J + 1):
        if beta[j] == 0:
            continue
        for l in range(j, J + 1):
            c[l] += beta[j] * (math.comb(J, j) * math.comb(J - j, l - j) * (-1)**(l - j))
    assert c[J] > 0, 'leading coefficient must be positive'
    # (R) real space. knots kappa = 2,4,...,2J;  Q_kappa(r) = sum_l c_l k_l (-1)^p C(2l,p) (kappa - r)^(2l+2), p = l - kappa/2
    Q = {}
    for kap in range(2, 2 * J + 1, 2):
        poly = fmpq_poly([0])
        for l in range(kap // 2, J + 1):
            if c[l] == 0:
                continue
            n = 2 * l; p = l - kap // 2
            kl = fmpq(6, 2**(n - 1) * math.factorial(n + 2))
            coef = c[l] * kl * ((-1)**p * math.comb(n, p))
            N = n + 2
            # (kap - r)^N
            pw = fmpq_poly([math.comb(N, i) * kap**(N - i) * (-1)**i for i in range(N + 1)])
            poly += coef * pw
        Q[kap] = poly
    stats = dict(checks=0)
    suffix = fmpq_poly([0])
    ok_all = True
    for m in range(J - 1, -1, -1):
        suffix = suffix + Q[2 * m + 2]
        if not check_piece(suffix, fmpq(2 * m), fmpq(2 * m + 2), 0, maxdepth, stats):
            ok_all = False
            out['real_space_fail_piece'] = m
            break
    out['real_space_ok'] = ok_all
    out['real_space_bernstein_polys'] = stats['checks']
    out.update({k: v for k, v in stats.items() if k != 'checks'})
    # (L) bound
    A = -sum(c[l] * M_exact(2 * l) for l in range(1, J + 1))
    C = sum(c[l] * math.comb(l, 2) for l in range(J + 1))
    flint.ctx.prec = 256
    pi = flint.arb.pi()
    aa = flint.arb(a.p) / a.q
    Aa = flint.arb(A.p) / A.q
    Ca = flint.arb(C.p) / C.q
    L = pi * aa * Aa - 8 * pi**2 * aa**4 / 9 * Ca
    out['A'] = float(A); out['C'] = float(C)
    out['L_ball'] = L.str(30, radius=True)
    out['L_lower'] = float(L.lower())
    out['J'] = J; out['D'] = D; out['a'] = str(a)
    out['PASS'] = bool(ok_all)
    print(json.dumps(out, indent=1))
    return out


if __name__ == '__main__':
    main(sys.argv[1])
