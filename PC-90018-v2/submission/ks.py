"""Krylov-Schur for the Perron root of a large nonnegative operator (trial vectors only; no proof burden)."""
import numpy as np
from scipy.linalg import schur, eig

def _chunked_combine(V, Z, m, out_rows, CH=1 << 20):
    # V[:out_rows] <- Z[:, :out_rows].T @ V[:m], done in column chunks (no full-size temporary)
    n = V.shape[1]
    for c0 in range(0, n, CH):
        sl = slice(c0, min(n, c0 + CH))
        V[:out_rows, sl] = Z[:, :out_rows].T @ V[:m, sl]

def perron_ks(mv, n, v0=None, tol=1e-11, m=14, p=5, maxit=400, log=None):
    V = np.empty((m + 1, n)); H = np.zeros((m + 1, m))
    v = np.ones(n) if v0 is None else np.array(v0, dtype=float).ravel()
    V[0] = v / np.linalg.norm(v); k = 0; nmv = 0; theta = None
    for it in range(maxit):
        for j in range(k, m):
            w = mv(V[j]); nmv += 1
            h = V[:j + 1] @ w; w -= h @ V[:j + 1]
            h2 = V[:j + 1] @ w; w -= h2 @ V[:j + 1]; h += h2
            bt = np.linalg.norm(w)
            H[:j + 1, j] = h; H[j + 1, j] = bt; V[j + 1] = w / bt
        Hm = H[:m, :m]; bm = H[m, m - 1]
        ev = eig(Hm, right=False); mags = np.sort(np.abs(ev))[::-1]; thr = mags[p - 1] * (1 - 1e-12)
        T, Z, sdim = schur(Hm, output='real', sort=lambda x, y: x * x + y * y >= thr * thr)
        # Perron Ritz pair inside the kept block
        w_, Y = eig(T[:sdim, :sdim]); i = int(np.argmax(w_.real)); theta = float(w_[i].real)
        y = np.real(Y[:, i]); y /= np.linalg.norm(y)
        res = abs(bm * float(Z[m - 1, :sdim] @ y))
        if log: log(it, nmv, theta, res / theta)
        if res / theta < tol:
            x = np.zeros(n); zy = Z[:, :sdim] @ y
            for c0 in range(0, n, 1 << 20):
                sl = slice(c0, min(n, c0 + (1 << 20))); x[sl] = zy @ V[:m, sl]
            x = np.abs(x); x /= x.max()
            return theta, x, nmv
        _chunked_combine(V, Z, m, sdim)
        V[sdim] = V[m]
        Hn = np.zeros((m + 1, m)); Hn[:sdim, :sdim] = T[:sdim, :sdim]; Hn[sdim, :sdim] = bm * Z[m - 1, :sdim]
        H = Hn; k = sdim
    raise RuntimeError('KS did not converge')

if __name__ == '__main__':
    import time, os
    rng = np.random.default_rng(0); n = 200000
    # test: nonnegative operator x -> P x with known Perron root (stochastic-like) plus slow modes
    d = np.concatenate([[1.0], 0.99 * rng.random(n - 1)]); Q = rng.random(n); Q /= Q.sum()
    mv = lambda x: d * x + 0.01 * Q * x.sum()
    t = time.time(); th, x, c = perron_ks(mv, n, tol=1e-12, log=lambda *a: None)
    r = mv(x) / x; print('theta', th, 'collatz', r.min(), r.max(), 'mv', c, time.time() - t)
