"""Non-rigorous float evidence: random multistart local minimisation of the two-point energy over the full
8-parameter class (lattice L of covolume 2, points {0, a}).  numpy/scipy; not a certificate.

E(L,a) = -3 + sum'_{p in L} f(|p|) + sum_{p in L} f(|p+a|) + (1/(2pi)) sum_{q in L*\\0} (1 + cos 2pi q.a) e^{-pi q^2}/q^2.
Parameters: upper-triangular basis U (6 numbers, diagonal through exp) rescaled to det 2, a in fractional coordinates.
Usage: python -I multistart.py n_starts seed > out.txt  (checkpoints to ms_<seed>.json every 25 starts)
"""
import sys, json, time
import numpy as np
from scipy.special import erfc
from scipy.optimize import minimize

RC = 4.2
def lll(B, delta=0.75):
    """LLL reduction of the columns of B (3x3)."""
    B = B.copy(); n = 3
    def gs(B):
        Q = np.zeros_like(B); mu = np.zeros((n, n))
        for i in range(n):
            v = B[:, i].copy()
            for j in range(i):
                mu[i, j] = B[:, i] @ Q[:, j] / (Q[:, j] @ Q[:, j]); v -= mu[i, j] * Q[:, j]
            Q[:, i] = v
        return Q, mu
    k = 1; it = 0
    while k < n and it < 500:
        it += 1
        Q, mu = gs(B)
        for j in range(k - 1, -1, -1):
            r = np.round(mu[k, j])
            if r:
                B[:, k] -= r * B[:, j]; Q, mu = gs(B)
        if Q[:, k] @ Q[:, k] >= (delta - mu[k, k - 1] ** 2) * (Q[:, k - 1] @ Q[:, k - 1]):
            k += 1
        else:
            B[:, [k, k - 1]] = B[:, [k - 1, k]]; k = max(k - 1, 1)
    return B

def lattice_pts(B, R, shift=None):
    Binv = np.linalg.inv(B)
    nb = np.ceil(R * np.linalg.norm(Binv, axis=1)).astype(int) + 1
    if nb.max() > 40:
        return None
    g = np.stack(np.meshgrid(*[np.arange(-b, b + 1) for b in nb], indexing='ij'), -1).reshape(-1, 3)
    P = g @ B.T
    if shift is not None:
        P = P + shift
    d = np.linalg.norm(P, axis=1)
    return P[d < R], d[d < R]

def energy(B, af):
    B = lll(B)
    a = B @ (af - np.floor(af))
    # wrap a into the Voronoi-ish cell
    out = lattice_pts(B, RC)
    if out is None:
        return np.inf
    P, d = out
    d = d[d > 1e-12]
    e = (erfc(np.sqrt(np.pi) * d) / d).sum()
    Pa, da = lattice_pts(B, RC + np.linalg.norm(a) + 1, a)
    m = da < RC
    if (da < 1e-6).any():
        return np.inf
    e += (erfc(np.sqrt(np.pi) * da[m]) / da[m]).sum()
    Bs = np.linalg.inv(B).T
    Q, dq = lattice_pts(Bs, 3.9)
    nz = dq > 1e-12
    Q = Q[nz]; dq = dq[nz]
    e += ((1 + np.cos(2 * np.pi * Q @ a)) * np.exp(-np.pi * dq ** 2) / dq ** 2).sum() / (2 * np.pi)
    return -3 + e

def unpack(x):
    U = np.array([[np.exp(x[0]), x[3], x[4]], [0, np.exp(x[1]), x[5]], [0, 0, np.exp(x[2])]])
    U *= (2 / np.linalg.det(U)) ** (1 / 3)
    return U, np.array(x[6:9])

def f(x):
    U, af = unpack(x)
    return energy(U, af)

E_BCC = -2.888461503053940
def main():
    n = int(sys.argv[1]); seed = int(sys.argv[2])
    rng = np.random.default_rng(seed)
    res = []; t0 = time.time()
    for i in range(n):
        x0 = np.concatenate([rng.normal(0, 0.35, 3), rng.uniform(-1, 1, 3), rng.uniform(0, 1, 3)])
        r = minimize(f, x0, method='Nelder-Mead', options={'maxiter': 4000, 'maxfev': 6000, 'xatol': 1e-7, 'fatol': 1e-12})
        r2 = minimize(f, r.x, method='BFGS', options={'gtol': 1e-9, 'maxiter': 400})
        best = r2 if r2.fun < r.fun else r
        U, af = unpack(best.x)
        res.append({'E': float(best.fun), 'dE': float(best.fun - E_BCC), 'x': best.x.tolist()})
        if (i + 1) % 25 == 0 or i + 1 == n:
            json.dump({'seed': seed, 'done': i + 1, 'results': res, 'elapsed_s': time.time() - t0}, open(f'ms_{seed}.json', 'w'))
            dEs = sorted(r['dE'] for r in res)
            print(f"{i+1} starts, {time.time()-t0:.0f}s, min dE = {dEs[0]:.3e}, 5 lowest = {[f'{v:.3e}' for v in dEs[:5]]}", flush=True)

if __name__ == '__main__':
    main()
