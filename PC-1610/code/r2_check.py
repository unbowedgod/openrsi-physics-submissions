"""R2: independent re-implementation of B for a shell file (no python-flint, no code shared with certify.py).

(A) rigorous, mpmath.iv interval arithmetic:
    H by the field-energy formula D/2 = int_0^inf N(r)^2/(2 r^2) dr  (closed form per shell, +2 for r>1);
    J = (3/4pi)^{1/3} sum m (m/V)^{1/3};
    W = int_0^1 g(t) dt, g = 1/(q(t)+q(2-t)), by the composite trapezoid rule on every breakpoint piece with the
    remainder bound |E| <= h^3/12 * max|g''| (g'' enclosed over the whole piece by interval evaluation of the
    explicit second derivative); at the branch point t=0 the range [0, c 2^-60] is bracketed by monotonicity
    and [c 2^-60, c] is split geometrically.
(B) float64, radial coordinate: W = (1/2) int_0^1 dN(r)/(r+f(r)) over the FULL radius range, f the co-motion,
    Gauss-Legendre 16 per r-piece, r = 1 - v^3 on the last piece (f ~ (1-r)^{1/3}).
"""
import json, sys, time
from fractions import Fraction as F
import numpy as np
from mpmath import iv

T = 10**12


def ivq(x):
    return iv.mpf(x.numerator) / iv.mpf(x.denominator)


def cbrt(x):
    return iv.exp(iv.log(x) / 3)


def rigorous(R, Mt, nsub=1):
    K = len(R)
    r = [F(x, T) for x in R]
    m = [F(x, T) for x in Mt]
    r0 = [F(0)] + r[:-1]
    acc = 0
    Mb, Me = [], []
    for x in Mt:
        Mb.append(F(acc, T)); acc += x; Me.append(F(acc, T))
    assert acc == 2 * T
    # H (field energy)
    H = iv.mpf(2)
    J = iv.mpf(0)
    for i in range(K):
        V = r[i] ** 3 - r0[i] ** 3
        b = m[i] / V
        c = Mb[i] - b * r0[i] ** 3
        term = ivq(c * b * (r[i] ** 2 - r0[i] ** 2) / 2 + b * b * (r[i] ** 5 - r0[i] ** 5) / 10)
        if c != 0:
            term += ivq(c * c) * (1 / ivq(r0[i]) - 1 / ivq(r[i])) / 2
        H += term
        if m[i]:
            J += ivq(m[i]) * cbrt(ivq(b))
    J *= cbrt(iv.mpf(3) / (4 * iv.pi))
    # W: pieces of t in [0,1]
    cuts = sorted({F(0), F(1)} | {x for x in Me if 0 < x < 1} | {2 - x for x in Me if 1 < x < 2})
    import bisect
    Me_f = Me

    def shell(t_lo, t_hi):
        k = bisect.bisect_left(Me_f, t_hi)
        while m[k] == 0:
            k += 1
        assert Mb[k] <= t_lo and t_hi <= Me[k]
        return k

    def line(k):  # Q(t) = a + s t
        s = (r[k] ** 3 - r0[k] ** 3) / m[k]
        return ivq(r0[k] ** 3 - Mb[k] * s), ivq(s)

    W = iv.mpf(0)
    err = iv.mpf(0)
    for a, b_ in zip(cuts[:-1], cuts[1:]):
        i = shell(a, b_)
        j = shell(2 - b_, 2 - a)
        ai, si = line(i)
        aj, sj = line(j)
        A, B_ = ivq(a), ivq(b_)
        subs = [(A, B_)]
        if a == 0 and r0[i] == 0:
            # q(t) ~ t^{1/3} at t=0: bracket [0, b 2^-60] by monotonicity, geometric pieces above it
            e0 = B_ / iv.mpf(2) ** 60
            lo_den = cbrt(ai + si * A) + cbrt(aj + sj * (2 - e0))
            hi_den = cbrt(ai + si * e0) + cbrt(aj + sj * (2 - A))
            W += e0 * iv.mpf([(1 / hi_den).a, (1 / lo_den).b])
            subs = [(B_ / iv.mpf(2) ** (k + 1), B_ / iv.mpf(2) ** k) for k in range(60)]

        def g(t):
            return 1 / (cbrt(ai + si * t) + cbrt(aj + sj * (2 - t)))
        for A, B_ in subs:
            # trapezoid on nsub sub-steps + remainder from g'' on the whole sub-piece
            h = (B_ - A) / nsub
            vals = [g(A + h * k) for k in range(nsub + 1)]
            W += h * (sum(vals[1:-1]) + (vals[0] + vals[-1]) / 2)
            X = iv.mpf([A.a, B_.b])
            p, s = cbrt(ai + si * X), cbrt(aj + sj * (2 - X))
            dp, ds = si / (3 * p**2), -sj / (3 * s**2)
            ddp, dds = -2 * si**2 / (9 * p**5), -2 * sj**2 / (9 * s**5)
            D, D1, D2 = p + s, dp + ds, ddp + dds
            g2 = 2 * D1**2 / D**3 - D2 / D**2
            err += (B_ - A) * h**2 / 12 * abs(g2).b
    W = W + iv.mpf([-err.b, err.b])
    A3 = iv.mpf(3) / 4 * cbrt(iv.mpf(3) / iv.pi)
    return H, W, J, (H - W) / (A3 * J), err


def float_radial(R, Mt):
    r = np.array(R, float) / T
    m = np.array(Mt, float) / T
    r0 = np.concatenate(([0.0], r[:-1]))
    V = r**3 - r0**3
    b = m / V
    Me = np.cumsum(m); Mb = Me - m
    pos = m > 0

    def N(x, k):
        return Mb[k] + b[k] * (x**3 - r0[k] ** 3)

    def f(x, k):  # co-motion radius for x in shell k
        t2 = 2 - N(x, k)
        j = np.minimum(np.searchsorted(Me, t2), len(m) - 1)
        return np.cbrt(np.maximum(r0[j] ** 3 + (t2 - Mb[j]) / b[j], 0))

    gx, gw = np.polynomial.legendre.leggauss(16)
    u = (gx + 1) / 2
    tot = 0.0
    for k in np.where(pos)[0]:
        # switch points inside shell k: N(x) = 2 - Me_j
        tt = 2 - Me
        sel = (tt > Mb[k]) & (tt < Me[k])
        xs = np.cbrt(r0[k] ** 3 + (tt[sel] - Mb[k]) / b[k])
        e = np.concatenate(([r0[k]], np.sort(xs), [r[k]]))
        lo, hi = e[:-1], e[1:]
        if k == len(m) - 1:   # last piece: x = 1 - v^3 * (1 - lo_last)
            L = 1 - lo[-1]
            xv = 1 - L * u**3
            tot += np.sum(gw / 2 * 3 * L * u**2 * 3 * b[k] * xv**2 / (xv + f(xv, k)))
            lo, hi = lo[:-1], hi[:-1]
        X = lo[:, None] + (hi - lo)[:, None] * u[None, :]
        tot += np.sum((hi - lo)[:, None] / 2 * gw[None, :] * 3 * b[k] * X**2 / (X + f(X, k)))
    W = tot / 2
    H = 2 + np.sum(np.where(r0 > 0, (Mb - b * r0**3) ** 2 * (1 / np.where(r0 > 0, r0, 1) - 1 / r) / 2, 0)
                   + (Mb - b * r0**3) * b * (r**2 - r0**2) / 2 + b * b * (r**5 - r0**5) / 10)
    J = (3 / (4 * np.pi)) ** (1 / 3) * np.sum(m * np.cbrt(b))
    A3 = 0.75 * (3 / np.pi) ** (1 / 3)
    return (H - W) / (A3 * J), H, W, J


if __name__ == "__main__":
    path = sys.argv[1]
    nsub = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    iv.prec = int(sys.argv[3]) if len(sys.argv) > 3 else 113
    rows = json.load(open(path))["shells"]
    R, Mt = [a for a, _ in rows], [b for _, b in rows]
    t0 = time.time()
    Bf, Hf, Wf, Jf = float_radial(R, Mt)
    print("(B) float radial: B=%.15f H=%.15f W=%.15f J=%.15f (%.1fs)" % (Bf, Hf, Wf, Jf, time.time() - t0), flush=True)
    t0 = time.time()
    H, W, J, Bv, err = rigorous(R, Mt, nsub)
    print("(A) iv: H=%s\n       W=%s (trapezoid remainder %s)\n       J=%s" % (H, W, err.b, J))
    import mpmath; print("(A) iv: B in [%s, %s]  (%.0fs)" % (mpmath.nstr(mpmath.mpf(Bv.a), 20), mpmath.nstr(mpmath.mpf(Bv.b), 20), time.time() - t0))
