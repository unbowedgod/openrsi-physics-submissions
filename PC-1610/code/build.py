"""R1: stationary radial profile (Euler-Lagrange fixed point) -> K-shell integer-tick witness.

EL for max B over radial densities with support [0,1] and the antipodal co-motion f (N(f(r)) = 2 - N(r)):
    y(r) = rho^{1/3} prop. to  int_r^1 [ N(s)/s^2 - 1/(s+f(s))^2 ] ds ,  y(1) = 0.
Shell edges equidistribute the Jensen loss of J: knot density per unit r prop. to (r y |y'|)^{2/3}
(the monitor used in issue #201; log.md shows it is the asymptotically optimal choice).
Masses = continuum N(r) at the edges, rounded on the cumulative scale so they sum to exactly 2*10^12.
usage: python build.py K floor n_grid out.json
"""
import json, sys
import numpy as np

T = 10**12


def left(f, x):
    """int_0^x f, trapezoid."""
    seg = (f[1:] + f[:-1]) * np.diff(x) / 2
    return np.concatenate([[0.0], np.cumsum(seg)])


def right(f, x):
    """int_x^1 f, trapezoid summed from the outer edge (keeps small tails accurate)."""
    seg = (f[1:] + f[:-1]) * np.diff(x) / 2
    return np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])


def profile(n=2**16, iters=3000, tol=1e-14):
    r = np.linspace(0.0, 1.0, n + 1)
    y = 1 - r**2
    for it in range(iters):
        w = r**2 * y**3
        tot = left(w, r)[-1]
        N, Nout = 2 * left(w, r) / tot, 2 * right(w, r) / tot   # mass inside / outside r
        # partner radius f(r): mass outside f(r) equals mass inside r
        f = np.where(N < 1, np.interp(N, Nout[::-1], r[::-1]), np.interp(Nout, N, r))
        E = np.divide(N, r**2, out=np.zeros_like(r), where=r > 0)
        drift = E - 1 / (r + f) ** 2
        ynew = np.maximum(right(drift, r), 0)
        ynew /= ynew.max()
        err = np.max(np.abs(ynew - y))
        y = 0.5 * y + 0.5 * ynew
        if err < tol:
            break
    w = r**2 * y**3
    N = 2 * left(w, r) / left(w, r)[-1]
    return r, y, N, drift, it, err


def shells(r, y, N, drift, K, floor):
    mon = (r * y * np.abs(drift)) ** (2 / 3)
    mon = np.maximum(mon, floor * mon.max())
    c = left(mon, r)
    edges = np.interp(np.linspace(0, c[-1], K + 1), c, r)
    Rt = np.rint(edges * T).astype(np.int64)
    Rt[-1] = T
    Mc = np.rint(np.interp(edges, r, N) * T).astype(np.int64)
    Mc[0], Mc[-1] = 0, 2 * T
    assert np.all(np.diff(Rt) > 0) and np.all(np.diff(Mc) >= 0)
    return [[int(a), int(b)] for a, b in zip(Rt[1:], np.diff(Mc))]


if __name__ == "__main__":
    K, floor, n, out = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    r, y, N, drift, it, err = profile(n)
    print("profile iters", it, "err %.2e" % err, flush=True)
    rows = shells(r, y, N, drift, K, floor)
    json.dump({"shells": rows}, open(out, "w"), separators=(",", ":"))
    print("wrote", out, K, "shells")
