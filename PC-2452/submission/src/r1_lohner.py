"""R1: certified first zero of the Lane-Emden solution theta_n, n = k + 3/2.

Rigorous interval method (python-flint arb, ball arithmetic):
  * start at xi0 from the contraction-lemma enclosure (see README, Lemma 2);
  * Taylor/Lohner integrator (order P, QR-stabilised parallelepipeds) on the state
    (theta, phi=theta', n), with n an interval parameter (n' = 0);
  * Lagrange remainder from a verified a-priori box (first-order Picard test);
  * end game once theta is small but certified positive (Lemma 3).
Every reported number is an arb ball that contains the true value.
"""
import sys, json
import numpy as np
from flint import arb, arb_mat, ctx

ctx.prec = 160


class D:
    """value + gradient w.r.t. (theta, phi, n); every entry an arb ball."""
    __slots__ = ("v", "g")

    def __init__(s, v, g=None):
        s.v = v if isinstance(v, arb) else arb(v)
        s.g = g if g is not None else [arb(0)] * 3

    def __add__(s, o):
        o = o if isinstance(o, D) else D(o)
        return D(s.v + o.v, [a + b for a, b in zip(s.g, o.g)])
    __radd__ = __add__

    def __neg__(s):
        return D(-s.v, [-a for a in s.g])

    def __sub__(s, o):
        return s + (-(o if isinstance(o, D) else D(o)))

    def __rsub__(s, o):
        return (-s) + o

    def __mul__(s, o):
        if not isinstance(o, D):
            o = arb(o)
            return D(s.v * o, [a * o for a in s.g])
        return D(s.v * o.v, [a * o.v + s.v * b for a, b in zip(s.g, o.g)])
    __rmul__ = __mul__

    def __truediv__(s, o):
        if not isinstance(o, D):
            o = arb(o)
            return D(s.v / o, [a / o for a in s.g])
        q = s.v / o.v
        return D(q, [(a - q * b) / o.v for a, b in zip(s.g, o.g)])


def dpow(a, n):
    """a**n for D a>0 and D n."""
    la = a.v.log()
    p = (n.v * la).exp()
    return D(p, [n.v * p / a.v * ga + p * la * gn for ga, gn in zip(a.g, n.g)])


def taylor(tau, th, ph, n, P, powf):
    """Taylor coefficients a_0..a_P of theta around xi = tau.
    xi th'' + 2 th' + xi th^n = 0:
      a_{k+2} = -a_{k+1}/tau - (tau p_k + p_{k-1}) / (tau (k+1)(k+2)),  p = theta^n,
      p_k = 1/(k a_0) sum_{j=1}^k (n j - (k - j)) a_j p_{k-j}."""
    a = [th, ph]
    p = [powf(th, n)]
    for k in range(0, P - 1):
        if k >= 1:
            s = 0
            for j in range(1, k + 1):
                s = s + (n * j - (k - j)) * a[j] * p[k - j]
            p.append(s / (a[0] * k))
        pk1 = p[k - 1] if k >= 1 else 0
        a.append(-a[k + 1] / tau - (tau * p[k] + pk1) / (tau * ((k + 1) * (k + 2))))
    return a


def apow(x, n):
    return (n * x.log()).exp()


def hull(lo, hi):
    return arb(lo).union(arb(hi))


def lo(x):
    return x.lower()


def hi(x):
    return x.upper()


def f_rhs(t, th, ph, n):
    return ph, -apow(th, n) - 2 * ph / t


def apriori(t0, h, Y):
    """Box B with Y + [0,h] f([t0,t0+h], B) inside B. Y = (th, ph, n) arb."""
    T = hull(t0, t0 + h)
    H = hull(0, h)
    th, ph, n = Y
    d1, d2 = f_rhs(T, th, ph, n)
    B = [th + H * d1, ph + H * d2]
    for _ in range(30):
        Bw = [b + arb(0, 2 * b.rad() + arb(1e-30)) for b in B]  # inflate
        if not (lo(Bw[0]) > 0):
            return None
        d1, d2 = f_rhs(T, Bw[0], Bw[1], n)
        N = [th + H * d1, ph + H * d2]
        if all(lo(x) > lo(bw) and hi(x) < hi(bw) for bw, x in zip(Bw, N)):
            return N  # Y + [0,h] f(T, Bw) inside int(Bw): solution stays in Bw, hence in N
        B = Bw
    return None


def step(t0, h, c, A, r, P):
    """One Lohner step. c: list of 3 arb (small balls), A: 3x3 numpy float, r: list of 3 arb."""
    Am = arb_mat([[arb(float(A[i, j])) for j in range(3)] for i in range(3)])
    rv = arb_mat([[x] for x in r])
    Y = [c[i] + (Am * rv)[i, 0] for i in range(3)]
    if not (lo(Y[0]) > 0):
        return None
    B = apriori(t0, h, Y)
    if B is None:
        return None
    T = hull(t0, t0 + h)
    hh = arb(h)
    # remainder over the a-priori box
    aR = taylor(T, B[0], B[1], Y[2], P, apow)
    remth = aR[P] * hh ** P
    remph = P * aR[P] * hh ** (P - 1)
    # polynomial part at the centre
    ac = taylor(arb(t0), c[0], c[1], c[2], P, apow)
    th_c = sum((ac[i] * hh ** i for i in range(P)), arb(0))
    ph_c = sum((i * ac[i] * hh ** (i - 1) for i in range(1, P)), arb(0))
    S = [th_c + remth, ph_c + remph, c[2]]
    # Jacobian of the Taylor polynomial over Y
    YJ = [Y[i].union(c[i]) for i in range(3)]  # segment [c, y] lies in this box
    dth = D(YJ[0], [arb(1), arb(0), arb(0)])
    dph = D(YJ[1], [arb(0), arb(1), arb(0)])
    dn = D(YJ[2], [arb(0), arb(0), arb(1)])
    ad = taylor(D(arb(t0)), dth, dph, dn, P, dpow)
    Jth = D(0)
    Jph = D(0)
    for i in range(P):
        Jth = Jth + ad[i] * (hh ** i)
    for i in range(1, P):
        Jph = Jph + ad[i] * (i * hh ** (i - 1))
    J = arb_mat([Jth.g, Jph.g, [arb(0), arb(0), arb(1)]])
    M = J * Am
    Mm = np.array([[float(M[i, j].mid()) for j in range(3)] for i in range(3)])
    # QR with columns ordered by size of their contribution
    w = np.array([np.linalg.norm(Mm[:, j]) * float(r[j].rad()) for j in range(3)])
    order = np.argsort(-w)
    Q, _ = np.linalg.qr(Mm[:, order])
    Qa = arb_mat([[arb(float(Q[i, j])) for j in range(3)] for i in range(3)])
    Qi = Qa.inv()
    cn = [arb(s.mid()) for s in S]
    Sv = arb_mat([[S[i] - cn[i]] for i in range(3)])
    rn = Qi * M * rv + Qi * Sv
    return cn, Q, [rn[i, 0] for i in range(3)], Y


def endgame(t, thY, phY, nlo):
    """Lemma 3. Requires theta(xa) in thY (lo>0), theta'(xa) in phY, every n >= nlo.
    Returns (xi1 enclosure, m1 enclosure) or None if the condition fails."""
    xa = arb(t)
    ma = -xa ** 2 * phY  # m(xi) = -xi^2 theta'(xi), increasing while theta > 0
    if not (lo(thY) > 0 and lo(ma) > 0 and hi(thY) < 1):
        return None
    if not (hi(thY) * hi(xa) < lo(ma)):
        return None
    ma_lo = arb(lo(ma))
    xb_hi = hi(1 / (1 / xa - arb(hi(thY)) / ma_lo))  # theta(xb) <= 0
    Mh = arb(hi(ma))
    cc = apow(arb(hi(thY)), arb(nlo))  # theta^n <= th_hi^nlo on [xa, xi1]

    def lowb(x):  # lower bound for theta(x), decreasing in x, valid while x <= xi1
        x = arb(x)
        return arb(lo(thY)) - (Mh - cc * xa ** 3 / 3) * (1 / xa - 1 / x) - cc * (x ** 2 - xa ** 2) / 6
    a_, b_ = t, float(xb_hi)
    for _ in range(80):
        mid = 0.5 * (a_ + b_)
        if lo(lowb(mid)) > 0:
            a_ = mid
        else:
            b_ = mid
    xi1 = hull(a_, xb_hi)
    m1 = hull(lo(ma), hi(Mh + cc * (arb(xb_hi) ** 3 - xa ** 3) / 3))
    return xi1, m1


def isect(a, b):
    if a is None:
        return b
    return a.intersection(b)


def run(nlo, nhi, xi0=2.0 ** -10, P=14, h0=0.25, th_stop=1e-3, verbose=False):
    N = hull(nlo, nhi)
    x0 = arb(xi0)
    e = x0 ** 2 / 6
    # Lemma 2 enclosure (valid for every n in N, 1 <= n, n xi0^2/6 < 1):
    #   1-e <= theta(xi0) <= 1 - e (1-e)^n,  -xi0/3 <= theta'(xi0) <= -(xi0/3)(1-e)^n,
    # (1-e)^n is smallest at n = nhi.
    assert nlo >= 1 and nhi * xi0 ** 2 / 6 < 1
    q = apow(1 - e, arb(nhi))
    th0 = hull(lo(1 - e), hi(1 - e * q))
    ph0 = hull(lo(-x0 / 3), hi(-(x0 / 3) * q))
    c = [arb(th0.mid()), arb(ph0.mid()), arb(N.mid())]
    A = np.eye(3)
    r = [th0 - c[0], ph0 - c[1], N - c[2]]
    t = xi0  # always a dyadic number; t + h is exact in binary64 (h dyadic >= 2^-40, t < 2^12)
    steps = 0
    XI1 = M1 = None
    while True:
        Am = arb_mat([[arb(float(A[i, j])) for j in range(3)] for i in range(3)])
        Y = [c[i] + (Am * arb_mat([[x] for x in r]))[i, 0] for i in range(3)]
        thY, phY = Y[0], Y[1]
        eg = endgame(t, thY, phY, nlo)
        if eg is not None:
            XI1, M1 = isect(XI1, eg[0]), isect(M1, eg[1])
        if hi(thY) < th_stop:
            break
        hcap = min(h0, 0.25 * t)  # Taylor radius about xi=t is limited by the singular point xi=0
        if hi(phY) < 0 and lo(thY) > 0:
            hcap = min(hcap, 0.3 * float(lo(thY)) / float(hi(abs(phY))))
        h = 2.0 ** np.floor(np.log2(hcap))
        res = None
        while res is None and h >= 2.0 ** -40:
            res = step(t, h, c, A, r, P)
            if res is None:
                h *= 0.5
        if res is None:
            break
        c, A, r, _ = res
        assert t + h - h == t
        t = t + h
        steps += 1
        if verbose and steps % 50 == 0:
            print(" xi=%.4f th=%s ph=%s" % (t, thY.str(5), phY.str(5)), file=sys.stderr)
    if XI1 is None:
        raise RuntimeError("no end-game certificate (stopped at xi=%g)" % t)
    return dict(n=[nlo, nhi], xi1=XI1, m1=M1, steps=steps, xa=t)


def fixed_point_data(k, out):
    """lambda, central density, ansatz amplitude for the M=1,R=1,E0=-1 normalisation."""
    n = arb(k) + arb(3) / 2
    xi1, m1 = out["xi1"], out["m1"]
    lam = xi1 / m1  # lambda = 1/(xi1 |theta'(xi1)|) = xi1/m1
    rho_c = xi1 ** 2 * lam / (4 * arb.pi())
    a = xi1 ** 2 / (4 * arb.pi() * apow(lam, n - 1))
    kk = arb(k)
    ck = 4 * arb.pi() * arb(2).sqrt() * (kk + 1).gamma() * arb(1.5).gamma() / (kk + arb(2.5)).gamma()
    return dict(lam=lam, rho_c=rho_c, a=a, ck=ck, amp=a / ck)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "points"
    if mode == "points":
        for k in [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
            n = k + 1.5
            o = run(n, n)
            fp = fixed_point_data(k, o)
            print(json.dumps(dict(k=k, n=n, xi1=o["xi1"].str(12, radius=True),
                                  m1=o["m1"].str(12, radius=True), lam=fp["lam"].str(10, radius=True),
                                  rho_c=fp["rho_c"].str(10, radius=True), amp=fp["amp"].str(10, radius=True),
                                  steps=o["steps"])), flush=True)
    elif mode == "range":
        nlo, nhi, w = float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
        x = nlo
        while x < nhi - 1e-15:
            y = min(nhi, x + w)
            o = run(x, y)
            print(json.dumps(dict(n=[x, y], xi1=o["xi1"].str(6, radius=True),
                                  m1=o["m1"].str(6, radius=True), steps=o["steps"])), flush=True)
            x = y
