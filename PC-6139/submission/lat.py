"""Rigorous (Arb ball arithmetic) evaluation of planar Epstein-zeta quantities.

Shape z = x + i y in the upper half plane; unit-area lattice with
q(m,n) = |m z + n|^2 / y, lambda = pi q.

Ewald / Riemann splitting (valid for sigma > 0, sigma != 1):
  pi^-sig Gamma(sig) E(z,sig) = 1/(sig-1) - 1/sig + S(z,sig),
  S(z,sig) = sum'_{(m,n)} [U(sig,lam) + U(1-sig,lam)],
  U(a,lam) = int_1^inf t^(a-1) e^(-lam t) dt,  V(a,lam) = dU/da = int_1^inf log t t^(a-1) e^(-lam t) dt.
d^k/dlam^k U(a,lam) = (-1)^k U(a+k,lam), same for V.
"""
from flint import arb, acb, ctx

ctx.prec = 80
PI = arb.pi()
LAM0 = 38.0          # lattice points with lambda > LAM0 go to the rigorous tail bound


def _integral(a, lam, k):
    """Enclosure of int_1^inf (log t)^k t^(a-1) e^(-lam t) dt for all a, lam in the given balls (lam > 0)."""
    lam_lo = arb(lam.lower())
    if not lam_lo > 0:
        raise ValueError("lambda must be positive")
    T = 1.0 + 45.0 / float(lam_lo.lower())
    am1 = a - 1

    def f(t, analytic):
        if analytic and not (t.real > 0):
            return acb("nan")
        lt = t.log()
        v = (am1 * lt).exp() * (-lam * t).exp()
        for _ in range(k):
            v = v * lt
        return v

    I = acb.integral(f, 1, T).real
    # tail on [T, inf): (log t)^k t^(a-1) <= t^N with N = max(0, ceil(a_hi - 1 + k)) since log t <= t, t >= 1
    import math
    N = max(0, math.ceil(float(a.upper()) - 1 + k))
    tail = (lam_lo * T).gamma_upper(N + 1) / lam_lo ** (N + 1)   # Gamma(N+1, lam_lo T)/lam_lo^(N+1)
    return I + arb(0, tail.upper())


def U(a, lam):
    return _integral(a, lam, 0)


def V(a, lam):
    return _integral(a, lam, 1)


def lattice_points(xlo, xhi, ylo, yhi, lam0=None):
    """Half-set of (m,n) != 0 (one of each +-pair) containing every point with lambda <= lam0 somewhere
    in the box [xlo,xhi]x[ylo,yhi] (floats; generous enumeration)."""
    import math
    if lam0 is None:
        lam0 = LAM0
    pts = []
    qmax = lam0 / math.pi * 1.0000001
    M = int(math.floor(math.sqrt(qmax / ylo))) + 1
    for m in range(0, M + 1):
        if m * m * ylo > qmax:
            break
        R = math.sqrt(qmax * yhi) + 1
        nlo = int(math.floor(-m * xhi - R)) - 1
        nhi = int(math.ceil(-m * xlo + R)) + 1
        for n in range(nlo, nhi + 1):
            if m == 0 and n <= 0:
                continue
            # lower bound of q over the box
            u_lo = min(abs(m * xlo + n), abs(m * xhi + n))
            if (m * xlo + n) * (m * xhi + n) <= 0:
                u_lo = 0.0
            qlo = u_lo * u_lo / yhi + m * m * ylo
            if qlo <= qmax:
                pts.append((m, n))
    return pts


def tail_bound(inv_r1sq, sig_hi, lam0=LAM0):
    """Bound on sum over ALL (m,n)!=0 with lambda > lam0 of max(|U(a,lam)|,|V(a,lam)|, and lam-derivative
    variants up to shift 2) for a <= sig_hi + 2, valid for any z with Im z <= yhi in the reduced domain
    (shortest q >= 1/y).  Uses |log t| <= t, t^(a-1) <= t^k with k = ceil(sig_hi+2),
    counting N(lam) <= (2 sqrt(lam y/pi) + 1)^2 <= kappa lam for lam >= lam0."""
    import math
    k = math.ceil(sig_hi + 2)
    L0 = arb(lam0)
    # N(lam) <= (2 sqrt(lam/(pi r1^2)) + 1)^2 (disjoint discs of radius r1/2), r1 = shortest vector length
    kappa = (2 * (arb(inv_r1sq) / PI).sqrt() + 1 / L0.sqrt()) ** 2
    # sum_{lam_p > L0} int_1^inf t^k e^{-lam_p t} dt <= kappa (L0+1) Gamma(k+1, L0)/L0^(k+1)
    b = kappa * (L0 + 1) * L0.gamma_upper(k + 1) / L0 ** (k + 1)
    return arb(b.upper())


def qlam(m, n, x, y):
    u = m * x + n
    return PI * (u * u / y + m * m * y)


def ST(x, y, sig, pts, _unused=None):
    """Enclosures of S(z,sig) and T(z,sig) (full sums over (m,n)!=0, both signs), z in the box x,y."""
    S = arb(0)
    T = arb(0)
    a2 = 1 - sig
    lmin = None
    for (m, n) in pts:
        lam = qlam(m, n, x, y)
        lmin = lam.lower() if lmin is None else min(lmin, lam.lower())
        S += U(sig, lam) + U(a2, lam)
        T += V(sig, lam) - V(a2, lam)
    # shortest vector has q <= 1/Im z <= qmax, hence is enumerated: r1^2 >= lmin/pi
    inv_r1sq = (PI / arb(lmin)).upper()
    tb = tail_bound(inv_r1sq, float(sig.upper()))
    S = 2 * S + arb(0, (2 * tb).upper())
    T = 2 * T + arb(0, (2 * tb).upper())
    return S, T


def Acoef(sig):
    return sig * (PI.log() - sig.digamma()) - 1


RHO_X = arb(1) / 2
RHO_Y = arb(3).sqrt() / 2
_rho_pts = None


def rho_ST(sig):
    global _rho_pts
    if _rho_pts is None:
        _rho_pts = lattice_points(0.5, 0.5, 0.8660254037, 0.8660254038)
    return ST(RHO_X, RHO_Y, sig, _rho_pts, 0.87)


def W_box(xlo, xhi, ylo, yhi, sig, rho_cache=None):
    """Enclosure of W = A(sig)(S(z)-S(rho)) + sig (T(z)-T(rho)) over the box (sig an arb ball).
    F_s(z)-F_s(rho) = pi^sig/Gamma(sig) * W with s = 2 sig."""
    x = arb((xlo + xhi) / 2, (xhi - xlo) / 2)
    y = arb((ylo + yhi) / 2, (yhi - ylo) / 2)
    # make the balls cover the float box exactly (outward)
    x = x.union(arb(xlo)).union(arb(xhi))
    y = y.union(arb(ylo)).union(arb(yhi))
    pts = lattice_points(xlo, xhi, ylo, yhi)
    Sz, Tz = ST(x, y, sig, pts, yhi)
    if rho_cache is None:
        Sr, Tr = rho_ST(sig)
    else:
        Sr, Tr = rho_cache
    return Acoef(sig) * (Sz - Sr) + sig * (Tz - Tr)


def tail_bound_pow(inv_r1sq, k, j, lam0=None):
    """Bound on sum over all lattice points with lambda_p > lam0 of lambda_p^j * int_1^inf t^k e^(-lambda_p t) dt.
    N(lam) <= kappa*lam; sum <= int kappa lam |g'| with g = lam^j e^(-lam t); Fubini:
    int_1^inf t^k Gamma(nu, L0 t) dt <= Gamma(nu+k+1, L0)/((k+1) L0^(k+1))."""
    L0 = arb(LAM0 if lam0 is None else lam0)
    kappa = (2 * (arb(inv_r1sq) / PI).sqrt() + 1 / L0.sqrt()) ** 2
    b = kappa * (j * L0.gamma_upper(j + k + 2) + L0.gamma_upper(j + k + 3)) / ((k + 1) * L0 ** (k + 1))
    return arb(b.upper())


def hessian_box(xlo, xhi, ylo, yhi, sig):
    """Interval enclosure of the (x,y)-Hessian of W(.,sig) over the box (rho part is z-independent)."""
    import math
    x = arb((xlo + xhi) / 2, (xhi - xlo) / 2).union(arb(xlo)).union(arb(xhi))
    y = arb((ylo + yhi) / 2, (yhi - ylo) / 2).union(arb(ylo)).union(arb(yhi))
    A = Acoef(sig)
    pts = lattice_points(xlo, xhi, ylo, yhi)
    hxx = arb(0); hxy = arb(0); hyy = arb(0)
    lmin = None
    for (m, n) in pts:
        u = m * x + n
        lam = PI * (u * u / y + m * m * y)
        lmin = lam.lower() if lmin is None else min(lmin, lam.lower())
        f1 = -A * (U(sig + 1, lam) + U(2 - sig, lam)) - sig * (V(sig + 1, lam) - V(2 - sig, lam))
        f2 = A * (U(sig + 2, lam) + U(3 - sig, lam)) + sig * (V(sig + 2, lam) - V(3 - sig, lam))
        lx = 2 * PI * m * u / y
        ly = PI * (m * m - u * u / (y * y))
        lxx = 2 * PI * m * m / y
        lxy = -2 * PI * m * u / (y * y)
        lyy = 2 * PI * u * u / (y * y * y)
        hxx += f2 * lx * lx + f1 * lxx
        hxy += f2 * lx * ly + f1 * lxy
        hyy += f2 * ly * ly + f1 * lyy
    inv_r1sq = (PI / arb(lmin)).upper()
    k = math.ceil(float(sig.upper()) + 2)
    tb = (2 * abs(A) + 2 * sig) * (4 * tail_bound_pow(inv_r1sq, k, 2) + 2 * tail_bound_pow(inv_r1sq, k, 1)) / arb(ylo) ** 2
    e = arb(0, tb.upper())
    return 2 * hxx + e, 2 * hxy + e, 2 * hyy + e


def posdef(hxx, hxy, hyy):
    """True if every symmetric matrix in the interval matrix is positive definite; returns lower eig bound."""
    a = hxx.lower(); c = hyy.lower()
    b = max(abs(hxy.lower()), abs(hxy.upper()))
    if a <= 0 or c <= 0:
        return False, None
    det = arb(a) * arb(c) - arb(b) ** 2
    return bool(det > 0), det
