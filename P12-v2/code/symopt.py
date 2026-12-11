"""Value + analytic gradient of I_c for rank-two symmetric inputs, and a threshold optimizer.

Input rho = sum_i |v_i><v_i| (unnormalised Dicke vectors v_i, sum ||v_i||^2 = 1); purification
sum_i |i>_R |v_i>, so the v_i need not be orthogonal.
"""
import numpy as np
from math import comb, lgamma
from scipy.optimize import minimize, brentq
from symcap import channel_params

LN2 = np.log(2.0)

class Kernel:
    """Precomputed sector kernels Kn[a,b,k] = X_N(|D_k><D_{k-(a-b)}|)_{ab} for one (M, r, s, K)."""
    def __init__(self, M, r, s, K):
        self.M, self.K = M, K
        al, be, lam = 1 - 2 * r, 2 * r, 1 - 2 * r - 2 * s
        det = np.zeros(K + 1)
        det[:3] = [al * be, al * al + be * be - lam * lam, al * be][: min(3, K + 1)]
        dpow = [np.eye(1, K + 1, 0)[0]]
        for _ in range(M // 2 + 1):
            dpow.append(np.convolve(dpow[-1], det)[: K + 1])
        lgM = np.array([lgamma(M + 1) - lgamma(k + 1) - lgamma(M - k + 1) for k in range(K + 1)])

        def mulphi(P):
            n = P.shape[0]
            Q = np.zeros((n + 1, n + 1, K + 1))
            Q[:n, :n, :] += al * P
            Q[:n, :n, 1:] += be * P[..., :-1]
            Q[:n, 1:, :] += lam * P
            Q[1:, :n, 1:] += lam * P[..., :-1]
            Q[1:, 1:, :] += be * P
            Q[1:, 1:, 1:] += al * P[..., :-1]
            return Q

        self.sectors = []
        P = np.zeros((1, 1, K + 1)); P[0, 0, 0] = 1.0
        N = M % 2
        if N == 1:
            P = mulphi(P)
        while N <= M:
            p = (M - N) // 2
            T = np.zeros((K + 1, K + 1))
            for k0 in range(K + 1):
                T[k0, k0:] = dpow[p][: K + 1 - k0]
            C = (P.reshape(-1, K + 1) @ T).reshape(N + 1, N + 1, K + 1)
            lgN = np.array([lgamma(N + 1) - lgamma(a + 1) - lgamma(N - a + 1) for a in range(N + 1)])
            A = np.arange(N + 1)
            D = A[:, None] - A[None, :]
            Kn = np.zeros_like(C)
            Lidx = np.zeros((N + 1, N + 1, K + 1), dtype=np.int64)
            valid = np.zeros((N + 1, N + 1, K + 1), dtype=bool)
            for k in range(K + 1):
                L = k - D
                ok = (L >= 0) & (L <= K)
                Lc = np.clip(L, 0, K)
                Kn[:, :, k] = np.where(ok, C[:, :, k] * np.exp(-(0.5 * (lgN[:, None] + lgN[None, :]) + 0.5 * (lgM[k] + lgM[Lc]))), 0.0)
                Lidx[:, :, k] = Lc
                valid[:, :, k] = ok
            mult = comb(M, p) - (comb(M, p - 1) if p >= 1 else 0)
            # drop numerically-empty sectors? keep all (exactness); store compactly
            self.sectors.append((N, float(mult), Kn, Lidx))
            P = mulphi(mulphi(P))
            N += 2

    @staticmethod
    def X(Kn, Lidx, psi, phi):
        # X[a,b] = sum_k psi[k] phi[k-(a-b)] Kn[a,b,k]
        return np.einsum("abk,k,abk->ab", Kn, psi, phi[Lidx], optimize=True)

    @staticmethod
    def grads(Kn, Lidx, H, psi, phi, K):
        # d tr(H X(psi,phi)) : g_psi[k] = sum_ab H[b,a] Kn[a,b,k] phi[L(a,b,k)]
        HT = H.T
        W = HT[:, :, None] * Kn
        gpsi = np.einsum("abk,abk->k", W, phi[Lidx])
        gphi = np.bincount(Lidx.ravel(), weights=(W * psi[None, None, :]).ravel(), minlength=K + 1)
        return gpsi, gphi

def _logm_h(X):
    e, U = np.linalg.eigh(X)
    e = np.maximum(e, 1e-300)
    return e, U

def value_grad(kern, vs, need_grad=True):
    """I_c (bits) and gradient wrt the list of unnormalised vectors vs (sum ||v||^2 = 1 assumed)."""
    n = len(vs); K = kern.K
    Ic = 0.0
    gs = [np.zeros(K + 1) for _ in range(n)]
    for N, mult, Kn, Lidx in kern.sectors:
        dim = N + 1
        Xs = {}
        for i in range(n):
            for j in range(n):
                Xs[(i, j)] = Kernel.X(Kn, Lidx, vs[i], vs[j])
        XB = sum(Xs[(i, i)] for i in range(n))
        XB = 0.5 * (XB + XB.T)
        Y = np.block([[Xs[(i, j)] for j in range(n)] for i in range(n)])
        Y = 0.5 * (Y + Y.T)
        eb, Ub = _logm_h(XB)
        er, Ur = _logm_h(Y)
        SB = -np.sum(eb * np.log2(eb)); SRB = -np.sum(er * np.log2(er))
        Ic += mult * (SB - SRB)
        if need_grad:
            GB = (Ub * (np.log2(eb) + 1 / LN2)) @ Ub.T      # dS = -tr(G dX)
            GR = (Ur * (np.log2(er) + 1 / LN2)) @ Ur.T
            for i in range(n):
                gp, gq = Kernel.grads(Kn, Lidx, GB, vs[i], vs[i], K)
                gs[i] += -mult * (gp + gq)
                for j in range(n):
                    H = GR[j * dim:(j + 1) * dim, i * dim:(i + 1) * dim]  # block multiplying X(i,j)
                    gp, gq = Kernel.grads(Kn, Lidx, H, vs[i], vs[j], K)
                    gs[i] += mult * gp
                    gs[j] += mult * gq
    return Ic, gs

def pack(us):
    return np.concatenate(us)

def make_obj(kern, masks):
    """objective over free params u (on masked supports), normalised jointly."""
    sizes = [int(m.sum()) for m in masks]
    def unpack(x):
        out, o = [], 0
        for m, sz in zip(masks, sizes):
            v = np.zeros(kern.K + 1); v[m] = x[o:o + sz]; o += sz; out.append(v)
        return out
    def f(x):
        nrm = np.linalg.norm(x)
        vs = unpack(x / nrm)
        Ic, gs = value_grad(kern, vs)
        gv = np.concatenate([g[m] for g, m in zip(gs, masks)])
        y = x / nrm
        gx = (gv - y * (y @ gv)) / nrm
        return -Ic, -gx
    return f, unpack
