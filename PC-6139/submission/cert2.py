"""Second-order Taylor-model enclosure of W(x,y,sigma) over a 3-box.

W(z,sig) = sum'_p f(lam_p(z), sig) - sum'_p f(lam_p(rho), sig),
f(lam,sig) = A(sig)[U(sig,lam)+U(1-sig,lam)] + sig[V(sig,lam)-V(1-sig,lam)],
I_k(a,lam) = int_1^inf (log t)^k t^(a-1) e^(-lam t) dt; U=I_0, V=I_1.
d/dlam I_k(a,lam) = -I_k(a+1,lam);  d/da I_k(a,lam) = I_{k+1}(a,lam).
F_s(z) - F_s(rho) = (pi^sig / Gamma(sig)) * W,  s = 2 sig.

Enclosure: W(box) in W(c) + grad W(c).h + 1/2 h^T H(box) h, with |h_i| <= half-widths,
grad at the center computed with thin inputs (sharp), H over the box with exact monotone ranges of I_k
(I_k is nondecreasing in a and nonincreasing in lam since the integrand is >= 0 on t >= 1).
"""
import math
from flint import arb, acb
import lat
from lat import PI, lattice_points

LOGPI = PI.log()


def ball(lo, hi):
    return arb((lo + hi) / 2, (hi - lo) / 2).union(arb(lo)).union(arb(hi))


def I(a, lam, k):
    """thin a, lam -> enclosure; ball a or lam -> exact monotone range."""
    if a.rad() == 0 and lam.rad() == 0:
        return lat._integral(a, lam, k)
    lo = lat._integral(arb(a.lower()), arb(lam.upper()), k)
    hi = lat._integral(arb(a.upper()), arb(lam.lower()), k)
    return arb(lo.lower()).union(arb(hi.upper()))


def psi_rng(s, n):
    """polygamma psi^(n) over s (s>0): n=0 increasing, n=1 decreasing, n=2 increasing (negative)."""
    if s.rad() == 0:
        return acb(s).polygamma(n).real if n > 0 else s.digamma()
    lo, hi = arb(s.lower()), arb(s.upper())
    f = (lambda t: t.digamma()) if n == 0 else (lambda t: acb(t).polygamma(n).real)
    a, b = f(lo), f(hi)
    return arb(min(a.lower(), b.lower())).union(arb(max(a.upper(), b.upper())))


def Acoefs(s):
    p0, p1, p2 = psi_rng(s, 0), psi_rng(s, 1), psi_rng(s, 2)
    A = s * (LOGPI - p0) - 1
    A1 = LOGPI - p0 - s * p1
    A2 = -2 * p1 - s * p2
    return A, A1, A2


def fderivs(lam, s, A, A1, A2, which):
    """Point/box values of derivatives of f(lam,s). which: subset of
    'f','fl','fs','fll','fls','fss'. shift j in lam-derivative order: I_k(a+j) with sign (-1)^j."""
    a1, a2 = s, 1 - s
    out = {}
    def blk(j, need):
        sg = -1 if j % 2 else 1
        c = {}
        for k in need:
            c[(k, 1)] = sg * I(a1 + j, lam, k)
            c[(k, 2)] = sg * I(a2 + j, lam, k)
        return c
    for w in which:
        j = w.count('l')
        ns = w.count('s')
        if ns == 0:
            c = blk(j, (0, 1))
            out[w] = A * (c[(0, 1)] + c[(0, 2)]) + s * (c[(1, 1)] - c[(1, 2)])
        elif ns == 1:
            c = blk(j, (0, 1, 2))
            out[w] = A1 * (c[(0, 1)] + c[(0, 2)]) + (A + 1) * (c[(1, 1)] - c[(1, 2)]) + s * (c[(2, 1)] + c[(2, 2)])
        else:
            c = blk(j, (0, 1, 2, 3))
            out[w] = (A2 * (c[(0, 1)] + c[(0, 2)]) + 2 * A1 * (c[(1, 1)] - c[(1, 2)])
                      + (A + 2) * (c[(2, 1)] + c[(2, 2)]) + s * (c[(3, 1)] - c[(3, 2)]))
    return out


def lam_derivs(m, n, x, y):
    u = m * x + n
    lam = PI * (u * u / y + m * m * y)
    lx = 2 * PI * m * u / y
    ly = PI * (m * m - u * u / (y * y))
    lxx = 2 * PI * m * m / y
    lxy = -2 * PI * m * u / (y * y)
    lyy = 2 * PI * u * u / (y * y * y)
    return lam, lx, ly, lxx, lxy, lyy


def tail_mag(inv_r1sq, s_hi, s_ball, ylo):
    """Rigorous bound on the contribution of all excluded lattice points (lam > LAM0) to |f|, |grad|,
    |Hessian entries| (all x,y,sigma second derivatives). Each I_k(a+j) with a<=s_hi+2, k<=3 is bounded
    termwise by int t^K e^{-lam t}, K=ceil(s_hi+2+3) (|log t|^k <= t^k). Coefficients bounded crudely.
    |lam_x|,|lam_y| <= 2 lam/y, second derivatives <= 2 lam/y^2."""
    K = math.ceil(s_hi + 5)
    A, A1, A2 = Acoefs(s_ball)
    C = 2 * (abs(A) + 2 * abs(A1) + abs(A2) + 2 * abs(s_ball) + 3)   # >= abs-coefficient sum of f, f_s, f_ss (f_ss: 2|A2|+4|A1|+2|A+2|+2s)
    T0 = lat.tail_bound_pow(inv_r1sq, K, 0)
    T1 = lat.tail_bound_pow(inv_r1sq, K, 1)
    T2 = lat.tail_bound_pow(inv_r1sq, K, 2)
    yl = arb(ylo)
    val = C * T0
    grad = C * T1 * 2 / yl + C * T0
    hess = C * (4 * T2 / (yl * yl) + 2 * T1 / (yl * yl) + 2 * T1 / yl + T0)
    return val.upper(), grad.upper(), hess.upper()


def lattice_sum(pts, x, y, s, order):
    """order 1: thin -> (val, gx, gy, gs); order 2: ball -> Hessian entries (xx,xy,yy,xs,ys,ss).
    Sums over half set; caller doubles."""
    A, A1, A2 = Acoefs(s)
    lmin = None
    if order == 1:
        v = gx = gy = gs = arb(0)
        for (m, n) in pts:
            lam, lx, ly, _, _, _ = lam_derivs(m, n, x, y)
            lmin = lam.lower() if lmin is None else min(lmin, lam.lower())
            d = fderivs(lam, s, A, A1, A2, ('f', 'fl', 'fs'))
            v += d['f']; gx += d['fl'] * lx; gy += d['fl'] * ly; gs += d['fs']
        return (v, gx, gy, gs), lmin
    hxx = hxy = hyy = hxs = hys = hss = arb(0)
    for (m, n) in pts:
        lam, lx, ly, lxx, lxy, lyy = lam_derivs(m, n, x, y)
        lmin = lam.lower() if lmin is None else min(lmin, lam.lower())
        d = fderivs(lam, s, A, A1, A2, ('fl', 'fll', 'fls', 'fss'))
        hxx += d['fll'] * lx * lx + d['fl'] * lxx
        hxy += d['fll'] * lx * ly + d['fl'] * lxy
        hyy += d['fll'] * ly * ly + d['fl'] * lyy
        hxs += d['fls'] * lx
        hys += d['fls'] * ly
        hss += d['fss']
    return (hxx, hxy, hyy, hxs, hys, hss), lmin


RHO_PTS = None


def rho_terms(s, order):
    """rho-lattice contributions (full sums incl. tail): order 1 thin s -> (val, d/ds); order 2 ball -> d2/ds2."""
    global RHO_PTS
    if RHO_PTS is None:
        RHO_PTS = lattice_points(0.5, 0.5, 0.8660254037, 0.8660254038)
    A, A1, A2 = Acoefs(s)
    x, y = lat.RHO_X, lat.RHO_Y
    acc = [arb(0), arb(0), arb(0)]
    lmin = None
    for (m, n) in RHO_PTS:
        lam = PI * ((m * x + n) ** 2 / y + m * m * y)
        lmin = lam.lower() if lmin is None else min(lmin, lam.lower())
        if order == 1:
            d = fderivs(lam, s, A, A1, A2, ('f', 'fs'))
            acc[0] += d['f']; acc[1] += d['fs']
        else:
            d = fderivs(lam, s, A, A1, A2, ('fss',))
            acc[2] += d['fss']
    tv, tg, th = tail_mag((PI / arb(lmin)).upper(), float(s.upper()), s, 0.866)
    if order == 1:
        return 2 * acc[0] + arb(0, tv), 2 * acc[1] + arb(0, tv)
    return 2 * acc[2] + arb(0, th)


_rho1 = {}
_rho2 = {}


def W_taylor(xlo, xhi, ylo, yhi, slo, shi, want_parts=False):
    xc, yc, sc = (xlo + xhi) / 2, (ylo + yhi) / 2, (slo + shi) / 2
    hx, hy, hs = (xhi - xlo) / 2, (yhi - ylo) / 2, (shi - slo) / 2
    pts = lattice_points(xlo, xhi, ylo, yhi)
    (v, gx, gy, gs), lmin1 = lattice_sum(pts, arb(xc), arb(yc), arb(sc), 1)
    if sc not in _rho1:
        _rho1[sc] = rho_terms(arb(sc), 1)
    rv, rs = _rho1[sc]
    xb, yb, sb = ball(xlo, xhi), ball(ylo, yhi), ball(slo, shi)
    H, lmin = lattice_sum(pts, xb, yb, sb, 2)
    if (slo, shi) not in _rho2:
        _rho2[(slo, shi)] = rho_terms(sb, 2)
    rss = _rho2[(slo, shi)]
    tv, tg, th = tail_mag((PI / arb(lmin)).upper(), shi, sb, ylo)
    ev, eg, eh = arb(0, tv), arb(0, tg), arb(0, th)
    val = 2 * v + ev - rv
    gx = 2 * gx + eg; gy = 2 * gy + eg; gs = 2 * gs + eg - rs
    hxx, hxy, hyy, hxs, hys, hss = [2 * h + eh for h in H]
    hss = hss - rss
    X, Y, S = arb(0, hx), arb(0, hy), arb(0, hs)
    lin = gx * X + gy * Y + gs * S
    quad = (hxx * X * X + hyy * Y * Y + hss * S * S) / 2 + hxy * X * Y + hxs * X * S + hys * Y * S
    # tighter: |gx|hx etc are symmetric, X*X in [0,hx^2] (arb gives [-hx^2,hx^2]); use explicit
    q2 = (arb(0).union(arb(hx) ** 2) * hxx + arb(0).union(arb(hy) ** 2) * hyy + arb(0).union(arb(hs) ** 2) * hss) / 2 \
        + hxy * X * Y + hxs * X * S + hys * Y * S
    res = val + lin + q2
    if want_parts:
        return res, dict(val=val, gx=gx, gy=gy, gs=gs, H=(hxx, hxy, hyy, hxs, hys, hss))
    return res
