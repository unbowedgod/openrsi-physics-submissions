# Portions adapted from D. Titov, physics-commons-research (github.com/DTitovAI/physics-commons-research,
# commit 5bd8ae1, problem-73-rydberg/rebuild.py), Apache License 2.0 (LICENSE-APACHE-2.0.txt).
# Modified for this work: see NOTICE.
"""Block-diagonal primal-dual IPM (same NT-scaled infeasible method as Titov's rebuild.py SDP.run), for
SDPs whose moment vector splits into independent measures coupled only through the linear rows A.
Schur complement H = blockdiag(H_mu); KKT reduced to S2 = sum_mu A_mu H_mu^{-1} A_mu^T (f x f)."""
import ctypes as ct, time
import numpy as np, scipy.linalg as la, scipy.sparse as sp
from math import sqrt
from pathlib import Path
lib = ct.CDLL(str(Path(__file__).resolve().with_name("kernel1.dylib")))
def ptr(x): return ct.c_void_p(x.ctypes.data)
def sym(x): return (x + x.T) * 0.5
def symlower(H):
    H += np.tril(H, -1).T * 0 + H.T  # full symmetric (small blocks)
    return H

class BL:
    def __init__(self, A, r, c, Ball, f, colmeas, blockmeas, prox=1.0):
        """A: (f + gram_rows) x n CSR (Titov layout: first f rows equality, rest = -Gram map with sqrt2 scaling)
        colmeas: measure id per column (columns contiguous per measure); blockmeas: measure id per Gram block."""
        self.f = f; self.r = r; self.c = c; self.n = len(c)
        self.b = np.array(list(map(len, Ball)), np.int32); self.N = int(self.b.sum())
        self.t = np.r_[0, np.cumsum(self.b * (self.b + 1) // 2)].astype(np.int64)
        self.i = [np.tril_indices(k) for k in self.b]
        self.fct = np.concatenate([np.where(i == j, 1.0, sqrt(2.0)) for i, j in self.i])
        self.As = A[:f].tocsr()
        M = (-A[f:]).tocsr(); M.sort_indices()
        M.data /= self.fct.repeat(np.diff(M.indptr))
        self.M = M
        self.mt = (M.T.tocsr() @ sp.diags(self.fct ** 2)).tocsr()
        colmeas = np.asarray(colmeas); blockmeas = np.asarray(blockmeas)
        assert np.all(np.diff(colmeas) >= 0) and np.all(np.diff(blockmeas) >= 0)
        self.meas = []
        nm = int(colmeas.max()) + 1
        cstart = np.searchsorted(colmeas, np.arange(nm + 1))
        bstart = np.searchsorted(blockmeas, np.arange(nm + 1))
        for mu in range(nm):
            c0, c1 = int(cstart[mu]), int(cstart[mu + 1])
            b0, b1 = int(bstart[mu]), int(bstart[mu + 1])
            r0, r1 = int(self.t[b0]), int(self.t[b1])
            Mm = M[r0:r1, c0:c1].tocsr(); Mm.sort_indices()
            Mfull = M[r0:r1]
            assert Mfull.nnz == Mm.nnz, "Gram block touches foreign measure"
            Am = self.As[:, c0:c1].tocsc()
            wrows = np.unique(Am.indices)
            self.meas.append(dict(c0=c0, c1=c1, b0=b0, b1=b1, M=Mm,
                                  bs=self.b[b0:b1].copy(), st=(self.t[b0:b1 + 1] - r0).astype(np.int32),
                                  free=np.asarray(Mm.getnnz(axis=0) == 0), wrows=wrows, A=Am[wrows].tocsr()))
        self.prox = prox
        # free columns whose A-columns are dependent get proximal treatment (like Titov's zv)
        fc = np.concatenate([me["c0"] + np.where(me["free"])[0] for me in self.meas]).astype(int)
        AF = self.As[:, fc].toarray()
        if len(fc):
            rk = np.linalg.matrix_rank(AF)
            pv = la.qr(AF, pivoting=True, mode="economic")[2]
            dep = set(fc[pv[rk:]].tolist())
        else:
            dep = set()
        for me in self.meas:
            idx = me["c0"] + np.arange(me["c1"] - me["c0"])
            me["prox"] = np.array([k in dep for k in idx])
            me["free"] = me["free"] & ~me["prox"]
        self.ndep = len(dep)

    def pack(self, m): return np.concatenate([a[ij] for a, ij in zip(m, self.i)])
    def unpack(self, v):
        out = []
        for k, ij, s, e in zip(self.b, self.i, self.t, self.t[1:]):
            m = np.empty((k, k)); m[ij] = v[s:e]; m.T[ij] = v[s:e]; out.append(m)
        return out

    def factor(self, W):
        """per measure: Cholesky of scaled H_mu restricted to Gram-touched columns; free columns handled exactly
        through the saddle system [[S_N, A_F],[A_F^T, 0]]."""
        f = self.f
        SN = np.zeros((f, f))
        self.fac = []
        for me in self.meas:
            n = me["c1"] - me["c0"]
            Mm = me["M"]
            Wm = W[me["b0"]:me["b1"]]
            keep = np.where(~me["free"])[0]
            if len(keep) == 0:
                self.fac.append(None); continue
            H = np.zeros((n, n))
            if len(Wm):
                wr = np.concatenate([np.pad(v.ravel(), (0, len(v))) for v in Wm])
                lib.schur1(n, len(Wm), ptr(me["bs"]), ptr(me["st"]), ptr(Mm.indptr), ptr(Mm.indices), ptr(Mm.data), ptr(wr), ptr(H))
            H = H + H.T
            if len(keep) < n:
                H = H[np.ix_(keep, keep)]
            px = me["prox"][keep]
            H[px, px] = 1.0
            dg = H.diagonal().copy()
            a = 1 / np.sqrt(np.maximum(dg, 1e-300))
            H *= a[:, None]; H *= a[None, :]
            H[np.arange(len(keep)), np.arange(len(keep))] += 1e-13
            cf = la.cho_factor(H, lower=True, overwrite_a=True, check_finite=False)
            Aa = (me["A"][:, keep] @ sp.diags(a)).tocsr()
            wr_ = me["wrows"]
            for c0 in range(0, Aa.shape[0], 512):
                Y = la.cho_solve(cf, Aa[c0:c0 + 512].toarray().T, check_finite=False)
                SN[np.ix_(wr_, wr_[c0:c0 + 512])] += Aa @ Y
            del Y
            self.fac.append((cf, a, keep))
        freecols = np.concatenate([me["c0"] + np.where(me["free"])[0] for me in self.meas]).astype(int)
        self.freecols = freecols
        AF = self.As[:, freecols].toarray()
        nf = len(freecols)
        dS = SN.diagonal().copy()
        e = 1 / np.sqrt(np.maximum(dS, 1e-300)); e[dS <= 0] = 1.0
        g = 1 / np.maximum(np.linalg.norm(AF * e[:, None], axis=0), 1e-300)
        K = np.zeros((f + nf, f + nf))
        K[:f, :f] = SN * e[:, None] * e[None, :]
        K[:f, f:] = AF * e[:, None] * g[None, :]
        K[f:, :f] = K[:f, f:].T
        self.lu = la.lu_factor(K, overwrite_a=True, check_finite=False)
        self.e = e; self.g = g

    def hsolve(self, v):
        out = np.zeros_like(v)
        for me, fc in zip(self.meas, self.fac):
            if fc is None: continue
            cf, a, keep = fc
            seg = v[me["c0"]:me["c1"]][keep]
            out[me["c0"] + keep] = a * la.cho_solve(cf, a * seg, check_finite=False)
        return out

    def solveh(self, b1, b2):
        dx, ww = self._solveh(b1, b2)
        for _ in range(getattr(self, 'refine', 2)):
            r1 = b1 - (self.Hmul(dx) - self.As.T @ ww)
            r2 = b2 - self.As @ dx
            ddx, dww = self._solveh(r1, r2)
            dx = dx + ddx; ww = ww + dww
        return dx, ww

    def Hmul(self, v):
        """H v = mt pack(W unpack(M v) W) (+ unit proximal diagonal on dependent free columns)"""
        ds = self.unpack(self.M @ v)
        out = self.mt @ self.pack([w_ @ d @ w_ for w_, d in zip(self._W, ds)])
        for me in self.meas:
            px = me["prox"]
            if px.any():
                idx = me["c0"] + np.where(px)[0]
                out[idx] += v[idx]
        return out

    def _solveh(self, b1, b2):
        """solve H dx + A^T y = b1, A dx = b2 exactly (H zero on free columns); returns dx, ww=-y"""
        As = self.As; f = self.f; fc = self.freecols
        k1 = self.hsolve(b1)
        r1 = As @ k1 - b2
        r2 = b1[fc]
        sol = la.lu_solve(self.lu, np.r_[self.e * r1, self.g * r2], check_finite=False)
        y = self.e * sol[:f]; dxF = -self.g * sol[f:]
        dx = k1 - self.hsolve(As.T @ y)
        dx[fc] = dxF
        return dx, -y

    def run(self, iters=40, log=print, tol=1e-9):
        c, As, r, M, mt, n, f, N, b = self.c, self.As, self.r, self.M, self.mt, self.n, self.f, self.N, self.b
        x = np.zeros(n); w = np.zeros(f)
        I = [np.eye(k) for k in b]
        S = [i * 0.15 for i in I]
        Z = [i * (1 / np.sqrt(N)) for i in I]
        start = time.time(); hist = []
        for it in range(iters):
            rp = M @ x - self.pack(S); ra = r - As @ x
            rd = c - mt @ self.pack(Z) - As.T @ w
            mu = sum(np.sum(s * z) for s, z in zip(S, Z)) / N
            err = max(np.max(abs(q)) for q in (rp, ra, rd))
            log(f"{it:2d} {time.time()-start:7.2f}   {c@x:.10f}  {r@w:.10f}   mu {mu:.1e} err {err:.1e} st {getattr(self,"steps",(0,0,0))[0]:.2f},{getattr(self,"steps",(0,0,0))[1]:.2f},{getattr(self,"steps",(0,0,0))[2]:.2f} [{np.max(abs(rp)):.1e} {np.max(abs(ra)):.1e} {np.max(abs(rd)):.1e}]")
            hist.append((c @ x, r @ w, mu, err))
            if it % 13 == 12:
                k = int(np.argmax(abs(rd)))
                me = [m for m in self.meas if m['c0'] <= k < m['c1']][0]
                loc = k - me['c0']
                log(f"   rd max at col {k}: free={bool(me['free'][loc])} prox={bool(me['prox'][loc])} Mnnz={self.M[:, k].nnz} c={c[k]:.3g} Acolnnz={self.As[:, k].nnz} ndep={self.ndep}")
            self.minerr = min(getattr(self, 'minerr', 1e9), err)
            if mu < 1e-6 and err < max(2e-5, 3 * self.minerr) and (not hasattr(self, 'best') or r @ w > self.best[2] or self.best[0] > max(2e-5, 3 * self.minerr)):
                self.best = (err, it, r @ w, x.copy(), w.copy(), [z.copy() for z in Z], [s_.copy() for s_ in S])
            if it == iters - 1 or (mu < tol and err < 1e-8):
                if hasattr(self, 'best'):
                    _, bi, bo, x, w, Z, S = self.best
                    log(f"best iterate {bi}: err {self.best[0]:.1e} dual {bo:.10f}")
                self.x, self.w, self.S, self.Z = x, w, S, Z
                return np.r_[-w, self.pack(Z) * self.fct]
            D = []; P = []; W = []; V = []; Si = []
            for s, z in zip(S, Z):
                L = np.linalg.cholesky(s)
                lam, u = np.linalg.eigh(sym(L.T @ z @ L))
                d = np.sqrt(np.maximum(lam, 1e-25))
                pp = (L @ u) / np.sqrt(d); v = np.linalg.inv(pp)
                P.append(pp); D.append(d); V.append(v)
                W.append(sym(v.T @ v)); Si.append(sym((v.T / d) @ v))
            self._W = W
            self.factor(W)
            const = -c - mt @ self.pack([sym(w_ @ ds @ w_) for w_, ds in zip(W, self.unpack(rp))])
            def direction(T):
                rhs = const if T is None else const + mt @ self.pack(T)
                dx, ww = self.solveh(rhs, ra)
                ds = self.unpack(M @ dx + rp)
                dz = [-z - sym(w_ @ d @ w_) for z, w_, d in zip(Z, W, ds)]
                if T is not None:
                    dz = [z + t for z, t in zip(dz, T)]
                return dx, ww - w, ds, dz
            def limits(ds, dz):
                l1 = 1.0; l2 = 1.0
                for v, p, d, g, t in zip(V, P, D, ds, dz):
                    a_ = v / np.sqrt(d[:, None]); u = p / np.sqrt(d)
                    l1 = max(l1, -np.linalg.eigvalsh(sym(a_ @ g @ a_.T))[0])
                    l2 = max(l2, -np.linalg.eigvalsh(sym(u.T @ t @ u))[0])
                return 1 / l1, 1 / l2
            ds, dz = direction(None)[2:]
            ap, ad = limits(ds, dz)
            mup = sum(np.sum((s + ap * g) * (z + ad * t)) for s, z, g, t in zip(S, Z, ds, dz)) / N
            sigma = min(0.85, max(0.01, (mup / mu) ** 3))
            T = []
            for v, p, d, g, t, si in zip(V, P, D, ds, dz, Si):
                corr = (v @ g @ v.T) @ (p.T @ t @ p)
                T.append(sym(sigma * mu * si - v.T @ ((corr + corr.T) / (d[:, None] + d[None, :])) @ v))
            dx, dw, ds, dz = direction(T)
            ap, ad = limits(ds, dz)
            ap *= 0.965; ad *= 0.965
            self.steps = (ap, ad, sigma)
            x += ap * dx; w += ad * dw
            S = [sym(s + ap * g) for s, g in zip(S, ds)]
            Z = [sym(z + ad * t) for z, t in zip(Z, dz)]
