"""Tammes search: penalty-energy monotonic basin hopping + SLP (LP) min-angle polish.

python opt.py N MODE SECONDS SEED
  MODE = rec   : basin hopping on the overlap energy at a target slightly above the table record,
                 starting from the table code (dl/cohn/cN.txt)
  MODE = rand  : fresh random starts -> Riesz s-energy continuation -> SLP polish
Any code whose float max-cosine beats the table is written to found/N_<cos>_<seed>.txt
"""
import sys, time, os
import numpy as np
from numba import njit
from scipy.optimize import minimize, linprog
from scipy.sparse import coo_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = {72: 0.906849285445, 85: 0.922004026342, 100: 0.933385128903, 110: 0.939026290863,
         130: 0.948266309315, 150: 0.955020893900, 161: 0.958127159882, 218: 0.968881995145,
         250: 0.972800862000, 400: 0.982882791368}


def unit(X):
    return X / np.linalg.norm(X, axis=1, keepdims=True)


def maxcos(U):
    G = U @ U.T
    np.fill_diagonal(G, -2.0)
    return G.max()


@njit(cache=True)
def pen_eg(x, D2):
    # overlap energy sum (D2 - |ui-uj|^2)^2 over pairs closer than D, on normalised points
    n = x.size // 3
    X = x.reshape(n, 3)
    U = np.empty((n, 3))
    nr = np.empty(n)
    for i in range(n):
        r = np.sqrt(X[i, 0] ** 2 + X[i, 1] ** 2 + X[i, 2] ** 2)
        nr[i] = r
        U[i] = X[i] / r
    g = np.zeros((n, 3))
    E = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            d0 = U[i, 0] - U[j, 0]; d1 = U[i, 1] - U[j, 1]; d2 = U[i, 2] - U[j, 2]
            s = d0 * d0 + d1 * d1 + d2 * d2
            if s < D2:
                t = D2 - s
                E += t * t
                f = -4.0 * t
                g[i, 0] += f * d0; g[i, 1] += f * d1; g[i, 2] += f * d2
                g[j, 0] -= f * d0; g[j, 1] -= f * d1; g[j, 2] -= f * d2
    out = np.empty((n, 3))
    for i in range(n):
        p = g[i, 0] * U[i, 0] + g[i, 1] * U[i, 1] + g[i, 2] * U[i, 2]
        for k in range(3):
            out[i, k] = (g[i, k] - p * U[i, k]) / nr[i]
    return E, out.ravel()


@njit(cache=True)
def riesz_eg(x, s):
    n = x.size // 3
    X = x.reshape(n, 3)
    U = np.empty((n, 3))
    nr = np.empty(n)
    for i in range(n):
        r = np.sqrt(X[i, 0] ** 2 + X[i, 1] ** 2 + X[i, 2] ** 2)
        nr[i] = r
        U[i] = X[i] / r
    # scale by current min distance to keep numbers sane for big s
    dmin = 10.0
    for i in range(n):
        for j in range(i + 1, n):
            d = np.sqrt((U[i, 0] - U[j, 0]) ** 2 + (U[i, 1] - U[j, 1]) ** 2 + (U[i, 2] - U[j, 2]) ** 2)
            if d < dmin:
                dmin = d
    g = np.zeros((n, 3))
    E = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            d0 = U[i, 0] - U[j, 0]; d1 = U[i, 1] - U[j, 1]; d2 = U[i, 2] - U[j, 2]
            d = np.sqrt(d0 * d0 + d1 * d1 + d2 * d2) / dmin
            if d > 2.5:
                continue
            e = d ** (-s)
            E += e
            f = -s * e / (d * d) / (dmin * dmin)
            g[i, 0] += f * d0; g[i, 1] += f * d1; g[i, 2] += f * d2
            g[j, 0] -= f * d0; g[j, 1] -= f * d1; g[j, 2] -= f * d2
    out = np.empty((n, 3))
    for i in range(n):
        p = g[i, 0] * U[i, 0] + g[i, 1] * U[i, 1] + g[i, 2] * U[i, 2]
        for k in range(3):
            out[i, k] = (g[i, k] - p * U[i, k]) / nr[i]
    return E, out.ravel()


def pen_min(U, D2, iters=3000):
    r = minimize(pen_eg, U.ravel(), args=(D2,), jac=True, method='L-BFGS-B',
                 options={'maxiter': iters, 'maxcor': 20, 'ftol': 1e-30, 'gtol': 1e-16})
    return unit(r.x.reshape(-1, 3)), r.fun


def riesz_min(U, s, iters=2000):
    r = minimize(riesz_eg, U.ravel(), args=(float(s),), jac=True, method='L-BFGS-B',
                 options={'maxiter': iters, 'maxcor': 20, 'ftol': 1e-15, 'gtol': 1e-12})
    return unit(r.x.reshape(-1, 3))


def tangent_basis(U):
    a = np.where(np.abs(U[:, :1]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    e1 = unit(np.cross(U, a))
    e2 = np.cross(U, e1)
    return e1, e2


def slp(U, r=1e-3, rmin=1e-15, maxit=400):
    """Sequential LP: maximise min angle. Returns (U, maxcos)."""
    n = len(U)
    c = maxcos(U)
    for _ in range(maxit):
        if r < rmin:
            break
        G = U @ U.T
        I, J = np.nonzero(np.triu(G > c - 2.5 * r - 1e-12, 1))
        e1, e2 = tangent_basis(U)
        cij = G[I, J]
        gi = U[J] - cij[:, None] * U[I]  # d cos / d u_i
        gj = U[I] - cij[:, None] * U[J]
        m = len(I)
        rows = np.repeat(np.arange(m), 5)
        cols = np.stack([2 * I, 2 * I + 1, 2 * J, 2 * J + 1, np.full(m, 2 * n)], 1).ravel()
        vals = np.stack([(gi * e1[I]).sum(1), (gi * e2[I]).sum(1),
                         (gj * e1[J]).sum(1), (gj * e2[J]).sum(1), -np.ones(m)], 1).ravel()
        A = coo_matrix((vals, (rows, cols)), shape=(m, 2 * n + 1)).tocsr()
        obj = np.zeros(2 * n + 1); obj[-1] = 1.0
        bounds = [(-r, r)] * (2 * n) + [(None, None)]
        res = linprog(obj, A_ub=A, b_ub=-cij, bounds=bounds, method='highs')
        if res.status != 0:
            r *= 0.5
            continue
        d = res.x[:2 * n].reshape(n, 2)
        V = unit(U + d[:, :1] * e1 + d[:, 1:] * e2)
        cv = maxcos(V)
        pred = c - res.x[-1]
        if cv < c and pred > 0:
            ratio = (c - cv) / pred
            U, c = V, cv
            r = r * 0.5 if ratio < 0.25 else (min(r * 1.5, 1e-2) if ratio > 0.75 else r)
        else:
            r *= 0.5
    return U, c


def load_table(n):
    return unit(np.loadtxt(os.path.join(HERE, '..', 'inputs', f'cohn_3_{n}.txt'), delimiter=','))


def save(n, U, c, tag):
    os.makedirs(os.path.join(HERE, 'found'), exist_ok=True)
    fn = os.path.join(HERE, 'found', f'{n}_{c:.15f}_{tag}.txt')
    np.savetxt(fn, U, delimiter=',', fmt='%.17g')
    return fn


def chord2(c):
    return 2.0 - 2.0 * c


def run_rec(n, secs, seed):
    rng = np.random.default_rng(seed)
    U0 = unit(np.loadtxt(START, delimiter=',')) if START else load_table(n)
    c0 = maxcos(U0)
    best_c = min(c0, TABLE[n])
    D2 = chord2(best_c) * (1 + 2e-6)  # target slightly better than record
    cur, Ecur = pen_min(U0, D2)
    t0 = time.time(); k = 0; acc = 0
    dmin = np.sqrt(chord2(best_c))
    print(f'N={n} rec start maxcos={c0:.15f} E0={Ecur:.3e}', flush=True)
    while time.time() - t0 < secs:
        k += 1
        V = cur.copy()
        mv = rng.random()
        if mv < 0.4:   # global jiggle
            V = unit(V + rng.normal(0, rng.choice([0.05, 0.1, 0.2, 0.35]) * dmin, V.shape))
        elif mv < 0.8:  # local jiggle around a random point
            p = V[rng.integers(n)]
            w = np.exp(-((V - p) ** 2).sum(1) / (2 * (rng.choice([1.5, 2.5, 4.0]) * dmin) ** 2))
            V = unit(V + rng.normal(0, 0.4 * dmin, V.shape) * w[:, None])
        else:           # relocate 1-3 points to random places
            for i in rng.choice(n, rng.integers(1, 4), replace=False):
                V[i] = unit(rng.normal(size=(1, 3)))[0]
        V, E = pen_min(V, D2)
        if E < Ecur * (1 - 1e-9):
            cur, Ecur = V, E; acc += 1
        if Ecur < 1e-24 or (k % 50 == 0):
            W, cw = slp(cur.copy(), r=1e-4)
            if cw < best_c - 1e-15:
                fn = save(n, W, cw, f's{seed}')
                print(f'  ** improved maxcos {cw:.15f} (table {TABLE[n]:.12f}) -> {fn}', flush=True)
                best_c = cw
                D2 = chord2(best_c) * (1 + 2e-6)
                cur, Ecur = pen_min(W, D2)
        if k % 50 == 0:
            print(f'  it={k} acc={acc} E={Ecur:.3e} t={time.time()-t0:.0f}s', flush=True)
    print(f'N={n} rec done it={k} best={best_c:.15f}', flush=True)


def run_mbh(n, secs, seed):
    """Monotonic basin hopping on the true max-cos: small local/global kicks -> penalty relax -> SLP."""
    rng = np.random.default_rng(seed)
    cur = unit(np.loadtxt(START, delimiter=',')) if START else load_table(n)
    cur, ccur = slp(cur, r=1e-5)
    D2 = chord2(ccur) * (1 + 1e-6)
    _, Ecur = pen_min(cur, D2, 1)
    dmin = np.sqrt(chord2(ccur))
    t0 = time.time(); k = 0; nslp = 0; stats = {}
    print(f'N={n} mbh start maxcos={ccur:.16f} table={TABLE[n]:.12f}', flush=True)
    while time.time() - t0 < secs and k < MAXIT:
        k += 1
        mv = rng.random()
        if mv < 0.6:
            a = rng.choice([0.01, 0.03, 0.1, 0.2]); R = rng.choice([1.2, 2.0, 3.0])
            p = cur[rng.integers(n)]
            w = np.exp(-((cur - p) ** 2).sum(1) / (2 * (R * dmin) ** 2))
            V = unit(cur + rng.normal(0, a * dmin, cur.shape) * w[:, None]); key = f'loc{a}/{R}'
        elif mv < 0.9:
            a = rng.choice([1e-3, 3e-3, 1e-2])
            V = unit(cur + rng.normal(0, a * dmin, cur.shape)); key = f'glob{a}'
        else:
            V = cur.copy(); V[rng.integers(n)] = unit(rng.normal(size=(1, 3)))[0]; key = 'reloc'
        V, E = pen_min(V, D2)
        st = stats.setdefault(key, [0, 0]); st[0] += 1
        if E < Ecur * 1.05:
            nslp += 1
            W, c = slp(V, r=1e-4)
            if c < ccur - 1e-16:
                st[1] += 1
                cur, ccur = W, c
                D2 = chord2(ccur) * (1 + 1e-6)
                _, Ecur = pen_min(cur, D2, 1)
                if ccur < TABLE[n] and not OUT:
                    fn = save(n, cur, ccur, f'm{seed}')
                print(f'  ** k={k} {key} maxcos {ccur:.16f} gain_vs_table={TABLE[n]-ccur:+.3e} t={time.time()-t0:.0f}s', flush=True)
        if k % 100 == 0:
            print(f'  it={k} slp={nslp} best={ccur:.16f} t={time.time()-t0:.0f}s '
                  + ' '.join(f'{a}:{b[1]}/{b[0]}' for a, b in sorted(stats.items()) if b[1]), flush=True)
    print(f'N={n} mbh done it={k} best={ccur:.16f} gain_vs_table={TABLE[n]-ccur:+.3e}', flush=True)
    if OUT:
        np.savetxt(OUT, cur, delimiter=',', fmt='%.17g')


def run_rand(n, secs, seed):
    rng = np.random.default_rng(seed)
    t0 = time.time(); k = 0; best = 2.0; hist = []
    while time.time() - t0 < secs:
        k += 1
        U = unit(rng.normal(size=(n, 3)))
        for s in (6, 12, 24, 48, 96):
            U = riesz_min(U, s, 600)
        c = maxcos(U)
        D2 = chord2(c) * (1 + 1e-3)
        U, _ = pen_min(U, D2, 2000)
        U, c = slp(U, r=2e-3)
        hist.append(c)
        tag = ''
        if c < best:
            best = c; tag = ' best'
            if c < TABLE[n] + 1e-6:
                save(n, U, c, f'r{seed}_{k}')
        print(f'  N={n} start={k} maxcos={c:.12f} gap={c-TABLE[n]:+.3e}{tag} t={time.time()-t0:.0f}s', flush=True)
    h = np.array(hist)
    print(f'N={n} rand done starts={k} best={best:.15f} gap={best-TABLE[n]:+.3e} '
          f'hits(<=table+1e-9)={(h <= TABLE[n] + 1e-9).sum()}', flush=True)


if __name__ == '__main__':
    n, mode, secs, seed = int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
    START = sys.argv[5] if len(sys.argv) > 5 and sys.argv[5] != '-' else None
    MAXIT = int(sys.argv[6]) if len(sys.argv) > 6 else 10 ** 9
    OUT = sys.argv[7] if len(sys.argv) > 7 else None
    {'rec': run_rec, 'rand': run_rand, 'mbh': run_mbh}[mode](n, secs, seed)
