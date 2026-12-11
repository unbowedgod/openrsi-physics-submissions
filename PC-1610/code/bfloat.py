"""Float evaluator of the PC-1610 trial ratio B for a radial shell density (R1 tool).

Shells: radii 0=r_0<r_1<...<r_K, masses m_i>=0 (sum 2), uniform density on each shell.
Mass coordinate t in [0,2]: Q(t)=q(t)^3 is piecewise linear (knots M_i, values r_i^3).
  H = D/2        = int_0^2 t Q^{-1/3} dt                  (closed form per shell)
  J = int rho^4/3 = (3/(4pi))^{1/3} sum_i m_i (m_i/V_i)^{1/3},  V_i=r_i^3-r_{i-1}^3
  W (pair energy) = int_0^1 dt / (q(t)+q(2-t))            (antipodal quantile coupling)
  B = (H-W)/(A3 J),  A3 = (3/4)(3/pi)^{1/3}
"""
import json, sys
import numpy as np

A3 = 0.75 * (3.0 / np.pi) ** (1.0 / 3.0)
GLX, GLW = np.polynomial.legendre.leggauss(20)


def load(path, ticks=10**12):
    rows = json.load(open(path))["shells"]
    r = np.array([a for a, _ in rows], float) / ticks
    m = np.array([b for _, b in rows], float) / ticks
    return r, m


def parts(r, m):
    r0 = np.concatenate(([0.0], r[:-1]))
    V = r**3 - r0**3
    b = m / V
    Mb = np.concatenate(([0.0], np.cumsum(m)[:-1]))
    I2 = (r**2 - r0**2) / 2
    I5 = (r**5 - r0**5) / 5
    H = np.sum(3 * b * (Mb * I2 + b * (I5 - r0**3 * I2)))
    J = (3 / (4 * np.pi)) ** (1 / 3) * np.sum(m * np.cbrt(b))
    W = pair(r, m)
    return H, W, J


def qfun(t, r, m):
    """Quantile radius q(t), t in [0,2]."""
    M = np.cumsum(m)
    Mb = M - m
    r0 = np.concatenate(([0.0], r[:-1]))
    i = np.clip(np.searchsorted(M, t, side="left"), 0, len(m) - 1)
    # skip empty shells: searchsorted 'left' on M picks the first shell with M_i>=t
    Q = r0[i] ** 3 + (t - Mb[i]) / np.where(m[i] > 0, m[i], 1.0) * (r[i] ** 3 - r0[i] ** 3)
    return np.cbrt(np.maximum(Q, 0.0))


def pair(r, m):
    M = np.cumsum(m)
    br = np.concatenate(([0.0], M[M < 1], 2 - M[(2 - M > 0) & (2 - M < 1)], [1.0]))
    br = np.unique(br)
    a, c = br[:-1], br[1:]
    # first piece: t = c*u^3 to remove the t^{1/3} endpoint singularity
    u = (GLX + 1) / 2
    t0 = c[0] * u**3
    W0 = np.sum(GLW / 2 * 3 * c[0] * u**2 / (qfun(t0, r, m) + qfun(2 - t0, r, m)))
    T = a[1:, None] + (c[1:] - a[1:])[:, None] * (GLX[None, :] + 1) / 2
    g = 1 / (qfun(T, r, m) + qfun(2 - T, r, m))
    W1 = np.sum((c[1:] - a[1:])[:, None] / 2 * GLW[None, :] * g)
    return W0 + W1


def B(r, m):
    H, W, J = parts(r, m)
    return (H - W) / (A3 * J)


if __name__ == "__main__":
    for p in sys.argv[1:]:
        r, m = load(p)
        H, W, J = parts(r, m)
        print(p, len(r), "B=%.15f" % ((H - W) / (A3 * J)), "H=%.15f W=%.15f J=%.15f" % (H, W, J))
