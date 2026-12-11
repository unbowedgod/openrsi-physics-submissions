"""Independent numerical (NOT rigorous) gap of the BKP transfer matrix, matrix-free.

Construction differs from kim_cert.py on purpose:
  - spin convention bit 1 = UP; factor order W = F U K (similar to K U F);
  - only translation symmetry: blocks (k1, k2) for all momenta k1, k2 in 0..t-1 (no reflection pairing);
  - momentum basis built with numpy phases; W_k = V_k^+ W V_k with the kick applied as a tensor contraction;
  - top eigenvalues by ARPACK (scipy eigs) or dense eigvals for small blocks; |lambda| within 1e-8 of 1 treated
    as unimodular and dropped.
usage: python num_gap.py t sigma hbar [nev]
"""
import os, sys, json, time
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigs


def kick(V, t):
    """apply exp(-i pi/4 sigma^x) on every site to the columns of V (2^t x d)"""
    d = V.shape[1]
    k1 = np.array([[1, -1j], [-1j, 1]]) / np.sqrt(2)
    X = V.reshape((2,) * t + (d,))
    for ax in range(t):
        X = np.moveaxis(np.tensordot(k1, X, axes=([1], [ax])), 0, ax)
    return X.reshape(1 << t, d)


def momentum_bases(t):
    N = 1 << t
    s = np.arange(N)
    bits = (s[:, None] >> np.arange(t)[None, :]) & 1
    spins = 2 * bits - 1                      # bit 1 = up
    m = spins.sum(1)
    zz = (spins * np.roll(spins, -1, axis=1)).sum(1)
    U = np.exp(1j * np.pi / 4 * (zz - t)).real.round().astype(int) if t > 1 else np.ones(N, int)
    # translation: site j -> j+1 (mod t), i.e. rotate bits
    rot = ((s << 1) | (s >> (t - 1))) & (N - 1)
    seen = np.zeros(N, bool)
    orbs = []
    for r in range(N):
        if seen[r]:
            continue
        o = [r]; x = rot[r]
        while x != r:
            o.append(x); x = rot[x]
        seen[o] = True
        orbs.append(o)
    bases = {}
    for k in range(t):
        cols, ms = [], []
        for o in orbs:
            p = len(o)
            if (k * p) % t:
                continue
            v = np.zeros(N, complex)
            v[o] = np.exp(-2j * np.pi * k * np.arange(p) / t) / np.sqrt(p)
            cols.append(v); ms.append(m[o[0]])
        bases[k] = (np.array(cols).T, np.array(ms))
    return bases, m, U


def block_top(Wa, ma, Wb, mb, sigma, nev):
    da, db = len(ma), len(mb)
    O = np.exp(-0.5 * sigma ** 2 * (ma[:, None] - mb[None, :]) ** 2)
    n = da * db
    WbH = Wb.conj().T
    if n <= 900:
        T = np.kron(Wa, Wb.conj()) * O.ravel()[None, :]
        lam = np.linalg.eigvals(T)
    else:
        mv = lambda x: (Wa @ (O * x.reshape(da, db)) @ WbH).ravel()
        op = LinearOperator((n, n), matvec=mv, dtype=complex)
        lam = eigs(op, k=min(nev, n - 2), which="LM", return_eigenvectors=False, tol=1e-12, maxiter=20000,
                   ncv=min(n - 1, max(3 * nev, 40)))
    a = np.abs(lam)
    keep = a < 1 - 1e-8
    nun = int(np.sum(~keep))
    return (float(a[keep].max()) if keep.any() else 0.0), nun, lam


def gap(t, sigma, hbar, nev=12):
    bases, m, U = momentum_bases(t)
    F = np.exp(-1j * hbar * m)
    Wk = {}
    for k, (V, ms) in bases.items():
        KV = kick(V, t)
        Wk[k] = V.conj().T @ ((F * U)[:, None] * KV)      # W = F U K
    best, where, nuni = 0.0, None, 0
    skip = os.environ.get("NUM_GAP_ALL_BLOCKS") != "1"
    for k1 in range(t):
        for k2 in range(t):
            # (k1,k2) ~ (-k1,-k2) (reflection on both copies), ~ (k2,k1) (a -> a^+, conjugate spectrum),
            # ~ (-k1,k2) and (k1,-k2) (reflection on one copy): compute one block per orbit
            orb = {(k1, k2), ((-k1) % t, (-k2) % t), (k2, k1), ((-k2) % t, (-k1) % t),
                   ((-k1) % t, k2), (k1, (-k2) % t), (k2, (-k1) % t), ((-k2) % t, k1)}
            if skip and (k1, k2) != min(orb):
                continue
            r, nun, _ = block_top(Wk[k1], bases[k1][1], Wk[k2], bases[k2][1], sigma, nev)
            nuni += nun * (len(orb) if skip else 1)
            if r > best:
                best, where = r, (k1, k2)
    return 1 - best, where, nuni


if __name__ == "__main__":
    t = int(sys.argv[1]); sigma = float(sys.argv[2]); hbar = float(sys.argv[3])
    nev = int(sys.argv[4]) if len(sys.argv) > 4 else 12
    t0 = time.time()
    g, w, nun = gap(t, sigma, hbar, nev)
    print(json.dumps(dict(t=t, sigma=sigma, hbar=hbar, num_gap=g, top_block=w, n_unimodular_seen=nun,
                          sec=round(time.time() - t0, 1))))
