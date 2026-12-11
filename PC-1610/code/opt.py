"""R1: optimize all K shell radii and masses jointly (L-BFGS, autograd gradient of exact B)."""
import json, sys, time
import autograd.numpy as anp
import numpy as np
from autograd import value_and_grad
from autograd.tracer import getval
from scipy.optimize import minimize
from bfloat import load, B as Bfloat

A3 = 0.75 * (3.0 / np.pi) ** (1.0 / 3.0)
GX, GW = np.polynomial.legendre.leggauss(int(sys.argv[3]) if len(sys.argv) > 3 else 10)


def unpack(x, K):
    a, c = x[:K], x[K:]
    ea = anp.exp(a - anp.max(a)); m = 2 * ea / anp.sum(ea)
    ec = anp.exp(c - anp.max(c)); V = ec / anp.sum(ec)
    return m, V


def Bx(x, K):
    m, V = unpack(x, K)
    R3 = anp.cumsum(V)
    R3b = anp.concatenate([anp.zeros(1), R3[:-1]])
    r = R3 ** (1 / 3)
    r0 = anp.concatenate([anp.zeros(1), r[:-1]])
    M = anp.cumsum(m)
    Mb = M - m
    b = m / V
    I2 = (r**2 - r0**2) / 2
    I5 = (r**5 - r0**5) / 5
    H = anp.sum(3 * b * (Mb * I2 + b * (I5 - R3b * I2)))
    J = (3 / (4 * np.pi)) ** (1 / 3) * anp.sum(m * b ** (1 / 3))
    # pair term: breakpoints of t in [0,1]
    Mv = getval(M)
    iA = np.where(Mv < 1)[0]
    iB = np.where((Mv > 1) & (Mv < 2))[0]
    brk = anp.concatenate([M[iA], 2 - M[iB], anp.ones(1)])
    order = np.argsort(getval(brk))
    brk = brk[order]
    lo = anp.concatenate([anp.zeros(1), brk[:-1]])
    hi = brk
    lov, hiv = getval(lo), getval(hi)
    keep = np.where(hiv > lov)[0]
    lo, hi = lo[keep], hi[keep]
    mid = (getval(lo) + getval(hi)) / 2
    i = np.minimum(np.searchsorted(Mv, mid), K - 1)          # shell of t
    j = np.minimum(np.searchsorted(Mv, 2 - mid), K - 1)      # shell of 2-t
    slope = V / m
    def q(t, k):
        return (R3b[k] + (t - Mb[k]) * slope[k]) ** (1 / 3)
    u = (GX + 1) / 2
    # first sub-interval [0,hi0]: t = hi0*u^3
    t0 = hi[0] * u**3
    W0 = anp.sum(GW / 2 * 3 * hi[0] * u**2 / (q(t0, i[0]) + q(2 - t0, j[0])))
    L = (hi[1:] - lo[1:])
    T = lo[1:, None] + L[:, None] * u[None, :]
    g = 1 / (q(T, i[1:, None]) + q(2 - T, j[1:, None]))
    W1 = anp.sum(L[:, None] / 2 * GW[None, :] * g)
    return (H - (W0 + W1)) / (A3 * J)


def x_from(r, m):
    m = np.maximum(m, 1e-300)
    V = np.diff(np.concatenate(([0.0], r**3)))
    return np.concatenate([np.log(m), np.log(V)])


def to_rm(x, K):
    m, V = unpack(x, K)
    return np.cbrt(np.cumsum(V)), m


if __name__ == "__main__":
    src, out = sys.argv[1], sys.argv[2]
    r, m = load(src) if src.endswith(".json") else np.load(src).T
    K = len(r)
    x0 = x_from(r, m)
    f = value_and_grad(lambda x: -Bx(x, K))
    v0, g0 = f(x0)
    print("start", -v0, "float check", Bfloat(r, m), flush=True)
    best = [x0, v0]
    t0 = time.time()
    def cb(x):
        pass
    it = [0]
    def fun(x):
        v, g = f(x)
        if v < best[1]:
            best[0], best[1] = x.copy(), v
        it[0] += 1
        if it[0] % 500 == 0:
            print(it[0], "%.13f" % -best[1], "%.0fs" % (time.time() - t0), flush=True)
            rr, mm = to_rm(best[0], K)
            np.save(out, np.stack([rr, mm], 1))
        return v, g
    res = minimize(fun, x0, jac=True, method="L-BFGS-B",
                   options={"maxiter": int(sys.argv[4]) if len(sys.argv) > 4 else 20000, "maxcor": 50, "ftol": 1e-16, "gtol": 1e-13})
    rr, mm = to_rm(best[0], K)
    np.save(out, np.stack([rr, mm], 1))
    print("done", res.message, "B=%.13f" % -best[1], "float", Bfloat(rr, mm), flush=True)
