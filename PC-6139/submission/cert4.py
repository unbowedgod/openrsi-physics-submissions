"""Third-order Taylor-model enclosure of
    Phi(x,y,sig) = F_{2 sig}(x+iy) - F_{2 sig}(rho),   F_s(L) = -sum'_p (s log|p| + 1)|p|^-s,
for unit-area planar lattices of shape z = x+iy (|p|^2 = q = |mz+n|^2/y), rho = e^{i pi/3}.

Phi(c+h) in Phi(c) + grad(c).h + 1/2 h^T H(c) h + 1/6 sum_{ijk} D3_{ijk}(box) h_i h_j h_k
 * Phi, grad, H at the box center c: Ewald / Chowla-Selberg representation (module cert2), thin inputs,
   tails exponentially small and rigorously bounded.
 * D3 over the box: direct lattice sum of closed-form third derivatives (Faa di Bruno through L = log q),
   interval arithmetic over the box, rigorous tail for q > Q0.
"""
import math
from flint import arb, acb
import lat, cert2
from cert2 import ball, PI, LOGPI

Q0 = 60.0
VARS = ('x', 'y', 's')
TRIPLES = [(0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1), (0, 0, 2), (0, 1, 2), (1, 1, 2), (0, 2, 2), (1, 2, 2), (2, 2, 2)]
MULT = {t: math.factorial(3) // (math.factorial(t.count(0)) * math.factorial(t.count(1)) * math.factorial(t.count(2)))
        for t in TRIPLES}


# ---------------------------------------------------------------- center: Ewald, thin
def _psi(s, n):
    return s.digamma() if n == 0 else acb(s).polygamma(n).real


def center_full(xc, yc, sc):
    """Phi, gradient (x,y,s) and Hessian (xx,xy,yy,xs,ys,ss) at a point; s = sigma = exponent/2."""
    s = arb(sc); x = arb(xc); y = arb(yc)
    A, A1, A2 = cert2.Acoefs(s)
    pts = lat.lattice_points(xc, xc, yc, yc)
    v = gx = gy = gs = arb(0)
    hxx = hxy = hyy = hxs = hys = hss = arb(0)
    lmin = None
    for (m, n) in pts:
        lam, lx, ly, lxx, lxy, lyy = cert2.lam_derivs(m, n, x, y)
        lmin = lam.lower() if lmin is None else min(lmin, lam.lower())
        d = cert2.fderivs(lam, s, A, A1, A2, ('f', 'fl', 'fs', 'fll', 'fls', 'fss'))
        v += d['f']; gx += d['fl'] * lx; gy += d['fl'] * ly; gs += d['fs']
        hxx += d['fll'] * lx * lx + d['fl'] * lxx
        hxy += d['fll'] * lx * ly + d['fl'] * lxy
        hyy += d['fll'] * ly * ly + d['fl'] * lyy
        hxs += d['fls'] * lx; hys += d['fls'] * ly; hss += d['fss']
    tv, tg, th = cert2.tail_mag((PI / arb(lmin)).upper(), sc, s, yc)
    ev, eg, eh = arb(0, tv), arb(0, tg), arb(0, th)
    rv, rs, rss = rho_center(sc)
    W = 2 * v + ev - rv
    Wx, Wy, Ws = 2 * gx + eg, 2 * gy + eg, 2 * gs + eg - rs
    Wxx, Wxy, Wyy, Wxs, Wys = [2 * h + eh for h in (hxx, hxy, hyy, hxs, hys)]
    Wss = 2 * hss + eh - rss
    # Phi = c W, c = pi^s/Gamma(s), c'/c = d = log pi - psi(s), c''/c = d^2 - psi'(s)
    c = PI ** s / s.gamma()
    dd = LOGPI - _psi(s, 0)
    c1 = c * dd
    c2 = c * (dd * dd - _psi(s, 1))
    P = c * W
    grad = (c * Wx, c * Wy, c1 * W + c * Ws)
    H = (c * Wxx, c * Wxy, c * Wyy, c1 * Wx + c * Wxs, c1 * Wy + c * Wys, c2 * W + 2 * c1 * Ws + c * Wss)
    return P, grad, H


_rho_c = {}


def rho_center(sc):
    if sc in _rho_c:
        return _rho_c[sc]
    s = arb(sc)
    A, A1, A2 = cert2.Acoefs(s)
    pts = lat.lattice_points(0.5, 0.5, 0.8660254037, 0.8660254038)
    x, y = lat.RHO_X, lat.RHO_Y
    a = [arb(0)] * 3
    lmin = None
    for (m, n) in pts:
        lam = PI * ((m * x + n) ** 2 / y + m * m * y)
        lmin = lam.lower() if lmin is None else min(lmin, lam.lower())
        d = cert2.fderivs(lam, s, A, A1, A2, ('f', 'fs', 'fss'))
        a = [a[0] + d['f'], a[1] + d['fs'], a[2] + d['fss']]
    tv, tg, th = cert2.tail_mag((PI / arb(lmin)).upper(), sc, s, 0.866)
    res = (2 * a[0] + arb(0, tv), 2 * a[1] + arb(0, tv), 2 * a[2] + arb(0, th))
    _rho_c[sc] = res
    return res


# ---------------------------------------------------------------- third derivatives: direct sum over box
def G_derivs(L, s):
    """derivatives of G(L,s) = -(sL+1) e^{-sL}: keys by (#L, #s)."""
    E = (-s * L).exp()
    sL = s * L
    return {
        (1, 0): s * s * L * E,
        (2, 0): s * s * E * (1 - sL),
        (3, 0): -s * s * s * E * (2 - sL),
        (0, 1): s * L * L * E,
        (0, 2): L * L * E * (1 - sL),
        (0, 3): -L * L * L * E * (2 - sL),
        (1, 1): s * L * E * (2 - sL),
        (1, 2): L * E * (2 - 4 * sL + sL * sL),
        (2, 1): s * E * (2 - 4 * sL + sL * sL),
    }


def q_derivs(m, n, x, y):
    u = m * x + n
    q = u * u / y + m * m * y
    d1 = (2 * m * u / y, m * m - u * u / (y * y))
    d2 = {(0, 0): 2 * m * m / y, (0, 1): -2 * m * u / (y * y), (1, 1): 2 * u * u / (y * y * y)}
    d3 = {(0, 0, 0): arb(0), (0, 0, 1): -2 * m * m / (y * y), (0, 1, 1): 4 * m * u / (y * y * y),
          (1, 1, 1): -6 * u * u / (y * y * y * y)}
    return q, d1, d2, d3


def third_direct(xlo, xhi, ylo, yhi, slo, shi, q0=None):
    if q0 is None:
        q0 = Q0
    pts = lat.lattice_points(xlo, xhi, ylo, yhi, lam0=math.pi * q0)
    x, y, s = ball(xlo, xhi), ball(ylo, yhi), ball(slo, shi)
    acc = {t: arb(0) for t in TRIPLES}
    qmin = None
    for (m, n) in pts:
        q, q1, q2, q3 = q_derivs(m, n, x, y)
        qmin = q.lower() if qmin is None else min(qmin, q.lower())
        L = q.log()
        # derivatives of L = log q in (x,y)
        L1 = (q1[0] / q, q1[1] / q)
        def L2(i, j):
            return q2[tuple(sorted((i, j)))] / q - q1[i] * q1[j] / (q * q)
        def L3(i, j, k):
            t = tuple(sorted((i, j, k)))
            return (q3[t] / q - (q2[tuple(sorted((i, j)))] * q1[k] + q2[tuple(sorted((i, k)))] * q1[j]
                                 + q2[tuple(sorted((j, k)))] * q1[i]) / (q * q) + 2 * q1[i] * q1[j] * q1[k] / (q * q * q))
        G = G_derivs(L, s)
        for t in TRIPLES:
            sp = [i for i in t if i < 2]
            ns = 3 - len(sp)
            if ns == 3:
                val = G[(0, 3)]
            elif ns == 2:
                val = G[(1, 2)] * L1[sp[0]]
            elif ns == 1:
                i, j = sp
                val = G[(2, 1)] * L1[i] * L1[j] + G[(1, 1)] * L2(i, j)
            else:
                i, j, k = sp
                val = (G[(3, 0)] * L1[i] * L1[j] * L1[k]
                       + G[(2, 0)] * (L2(i, j) * L1[k] + L2(i, k) * L1[j] + L2(j, k) * L1[i])
                       + G[(1, 0)] * L3(i, j, k))
            acc[t] += val
    # tail over q > q0 (L = log q >= 1): bound each G-derivative by a polynomial in L times E = q^-s, then
    # sum_{q_p > q0} L^k q^-s <= Tk (cert3.tail_sum).  Chain factors |L_i| <= 2/y, |L_ij| <= 6/y^2,
    # |L_ijk| <= 34/y^3 (from |q_i| <= 2q/y, |q_ij| <= 2q/y^2, |q_ijk| <= 6q/y^3).
    import cert3
    inv_r1sq = 1.0 / qmin
    T = [cert3.tail_sum(inv_r1sq, slo, k, q0=q0, sig_hi=shi) for k in range(5)]
    S = arb(shi); iy = 1 / arb(ylo)
    # |G_L| <= S^2 L ; |G_LL| <= S^2 (S L + 1) ; |G_LLL| <= S^3 (S L + 2)
    # |G_Ls| <= S L (S L + 2) ; |G_LLs| <= S (S^2 L^2 + 4 S L + 2) ; |G_Lss| <= L (S^2 L^2 + 4 S L + 2)
    # |G_sss| <= L^3 (S L + 2)
    t3 = iy ** 3 * (8 * S ** 3 * (S * T[1] + 2 * T[0]) + 36 * S * S * (S * T[1] + T[0]) + 34 * S * S * T[1])
    t2 = iy * iy * (4 * S * (S * S * T[2] + 4 * S * T[1] + 2 * T[0]) + 6 * S * (S * T[2] + 2 * T[1]))
    t1 = 2 * iy * (S * S * T[3] + 4 * S * T[2] + 2 * T[1])
    t0 = S * T[4] + 2 * T[3]
    tails = {0: t3, 1: t2, 2: t1, 3: t0}
    return {t: 2 * acc[t] + arb(0, tails[t.count(2)].upper()) for t in TRIPLES}


_rho3 = {}


def rho_third(slo, shi):
    key = (slo, shi)
    if key not in _rho3:
        e = 1e-13
        _rho3[key] = third_direct(0.5, 0.5, math.sqrt(3) / 2 - e, math.sqrt(3) / 2 + e, slo, shi)[(2, 2, 2)]
    return _rho3[key]


def phi_box(xlo, xhi, ylo, yhi, slo, shi, parts=False):
    c = ((xlo + xhi) / 2, (ylo + yhi) / 2, (slo + shi) / 2)
    h = ((xhi - xlo) / 2, (yhi - ylo) / 2, (shi - slo) / 2)
    P, g, H = center_full(*c)
    D3 = third_direct(xlo, xhi, ylo, yhi, slo, shi)
    D3[(2, 2, 2)] = D3[(2, 2, 2)] - rho_third(slo, shi)
    hb = [arb(0, hi) for hi in h]
    sq = [arb(0).union(arb(hi) ** 2) for hi in h]
    hxx, hxy, hyy, hxs, hys, hss = H
    res = P + g[0] * hb[0] + g[1] * hb[1] + g[2] * hb[2] \
        + (hxx * sq[0] + hyy * sq[1] + hss * sq[2]) / 2 + hxy * hb[0] * hb[1] + hxs * hb[0] * hb[2] + hys * hb[1] * hb[2]
    R = arb(0)
    for t in TRIPLES:
        R += MULT[t] * abs(D3[t]) * arb(h[t[0]]) * arb(h[t[1]]) * arb(h[t[2]])
    res = res + arb(0, (R / 6).upper())
    if parts:
        return res, dict(P=P, g=g, H=H, D3=D3)
    return res
