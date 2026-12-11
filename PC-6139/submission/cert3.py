"""Taylor-model enclosure of Phi(x,y,sig) = F_{2 sig}(z) - F_{2 sig}(rho) over a 3-box, z = x+iy.

F_s(L) = -sum'_p (s log|p| + 1)|p|^-s  (Bétermin, arXiv:2104.09795, Conj. 1.3), unit-area lattice of shape z,
|p|^2 = q(m,n) = |mz+n|^2/y, so F = sum' g(q,sig), g(q,sig) = -(sig log q + 1) q^-sig.

Phi(box) in Phi(c) + grad Phi(c).h + 1/2 h^T H(box) h   (|h_i| <= half widths)
 - Phi(c), grad Phi(c): Ewald/Chowla-Selberg form (cert2), thin inputs, exponentially small tails.
 - H(box): direct lattice sum of closed-form second derivatives of g, interval arithmetic over the box,
   terms with q <= Q0 explicitly, rigorous polynomial tail bound for q > Q0.
"""
import math
from flint import arb, acb
import lat, cert2
from cert2 import ball, PI, LOGPI

Q0 = 60.0


def pts_direct(xlo, xhi, ylo, yhi, q0=Q0):
    """half set of (m,n) (one per +-pair) containing all points with q <= q0 somewhere in the box"""
    return lat.lattice_points(xlo, xhi, ylo, yhi, lam0=math.pi * q0)


def tail_J(Q, sig, k):
    """J_k = int_Q^inf (log t)^k t^-sig dt  (sig>1), closed form; Q, sig arb (sig thin lower bound used by caller)."""
    L = Q.log(); a = sig - 1
    tot = arb(0)
    for i in range(k + 1):
        tot += arb(math.factorial(k) // math.factorial(k - i)) * L ** (k - i) / a ** (i + 1)
    return Q ** (-a) * tot


def tail_sum(inv_r1sq, sig_lo, k, q0=Q0, sig_hi=None):
    """Bound on sum over lattice points with q > q0 of (log q)^k q^-sig, for every sig >= sig_lo (> 1),
    valid when q0 >= e^{k/sig_lo} and q0 >= e. N(t) <= (2 sqrt(t)/r1 + 1)^2 <= kappa t for t >= q0.
    sum <= int_{q0}^inf kappa t |g'(t)| dt <= kappa (sig+k) J_k."""
    Q = arb(q0); s = arb(sig_lo)
    assert q0 >= math.e and q0 >= math.exp(k / sig_lo)
    kappa = (2 * arb(inv_r1sq).sqrt() + 1 / Q.sqrt()) ** 2
    # for sig in [sig_lo, sig_hi]: (sig+k) <= sig_hi+k and J_k(sig) <= J_k(sig_lo)
    return kappa * (arb(sig_hi) + k) * tail_J(Q, s, k)


def hess_direct(xlo, xhi, ylo, yhi, slo, shi, pts=None):
    """Interval enclosure of the 3x3 Hessian of F_{2sig}(z) over the box (variables x, y, sig).
    Returns (hxx, hxy, hyy, hxs, hys, hss)."""
    if pts is None:
        pts = pts_direct(xlo, xhi, ylo, yhi)
    x, y, s = ball(xlo, xhi), ball(ylo, yhi), ball(slo, shi)
    hxx = hxy = hyy = hxs = hys = hss = arb(0)
    qmin = None
    s2 = s * s
    for (m, n) in pts:
        u = m * x + n
        q = (u * u + m * m * y * y) / y
        qmin = q.lower() if qmin is None else min(qmin, q.lower())
        L = q.log()
        qs = (-s * L).exp()               # q^-sig
        qx = 2 * m * u / y
        qy = m * m - u * u / (y * y)
        qxx = 2 * m * m / y
        qxy = -2 * m * u / (y * y)
        qyy = 2 * u * u / (y * y * y)
        gq = s2 * L * qs / q
        gqq = s2 * qs / (q * q) * (1 - (s + 1) * L)
        gqs = (2 * s * L - s2 * L * L) * qs / q
        gss = (L * L - s * L * L * L) * qs
        hxx += gqq * qx * qx + gq * qxx
        hxy += gqq * qx * qy + gq * qxy
        hyy += gqq * qy * qy + gq * qyy
        hxs += gqs * qx
        hys += gqs * qy
        hss += gss
    # tail: q > Q0 for all excluded points. With |q_x|,|q_y| <= 2q/y and |q_ab| <= 2q/y^2 and |log q| = log q:
    # |gqq| q_x^2 + |gq||q_xx| <= (4 s^2/y^2)(1+(s+1)L) q^-s + (2 s^2/y^2) L q^-s
    # |gqs||q_x| <= (2/y)(2 s L + s^2 L^2) q^-s ;  |gss| <= (L^2 + s L^3) q^-s
    inv_r1sq = 1.0 / qmin
    T = [tail_sum(inv_r1sq, slo, k, sig_hi=shi) for k in range(4)]
    S = arb(shi); yl = arb(ylo)
    t_xy = (4 * S * S / (yl * yl)) * (T[0] + (S + 1) * T[1]) + (2 * S * S / (yl * yl)) * T[1]
    t_s = (2 / yl) * (2 * S * T[1] + S * S * T[2])
    t_ss = T[2] + S * T[3]
    e1, e2, e3 = arb(0, t_xy.upper()), arb(0, t_s.upper()), arb(0, t_ss.upper())
    return (2 * hxx + e1, 2 * hxy + e1, 2 * hyy + e1, 2 * hxs + e2, 2 * hys + e2, 2 * hss + e3)


_rho_hss = {}


def rho_hss(slo, shi):
    key = (slo, shi)
    if key not in _rho_hss:
        eps = 1e-12
        H = hess_direct(0.5, 0.5, math.sqrt(3) / 2 - eps, math.sqrt(3) / 2 + eps, slo, shi)
        _rho_hss[key] = H[5]
    return _rho_hss[key]


_rho1 = {}


def center_phi(xc, yc, sc):
    """Phi and its gradient (x,y,sig) at a point, via the Ewald form."""
    pts = lat.lattice_points(xc, xc, yc, yc)
    s = arb(sc)
    (v, gx, gy, gs), lmin = cert2.lattice_sum(pts, arb(xc), arb(yc), s, 1)
    tv, tg, th = cert2.tail_mag((PI / arb(lmin)).upper(), sc, s, yc)
    ev, eg = arb(0, tv), arb(0, tg)
    if sc not in _rho1:
        _rho1[sc] = cert2.rho_terms(s, 1)
    rv, rs = _rho1[sc]
    W = 2 * v + ev - rv
    Wx = 2 * gx + eg; Wy = 2 * gy + eg; Ws = 2 * gs + eg - rs
    c = PI ** s / s.gamma()
    dlogc = LOGPI - s.digamma()
    return c * W, c * Wx, c * Wy, c * (dlogc * W + Ws)


def phi_box(xlo, xhi, ylo, yhi, slo, shi, parts=False):
    xc, yc, sc = (xlo + xhi) / 2, (ylo + yhi) / 2, (slo + shi) / 2
    hx, hy, hs = (xhi - xlo) / 2, (yhi - ylo) / 2, (shi - slo) / 2
    P, Px, Py, Ps = center_phi(xc, yc, sc)
    H = list(hess_direct(xlo, xhi, ylo, yhi, slo, shi))
    H[5] = H[5] - rho_hss(slo, shi)
    hxx, hxy, hyy, hxs, hys, hss = H
    X, Y, S = arb(0, hx), arb(0, hy), arb(0, hs)
    sq = lambda h: arb(0).union(arb(h) ** 2)
    res = P + Px * X + Py * Y + Ps * S + (hxx * sq(hx) + hyy * sq(hy) + hss * sq(hs)) / 2 \
        + hxy * X * Y + hxs * X * S + hys * Y * S
    if parts:
        return res, dict(P=P, grad=(Px, Py, Ps), H=H)
    return res
