"""Truncated kernel for optimisation at large M (NOT used for certification).
Keeps output excitations a,b <= A (exact truncation of the polynomial, the kept entries are exact)
and only sectors whose vacuum-input weight p_N exceeds pcut. Drop-in replacement for symopt.Kernel."""
import numpy as np
from math import comb, lgamma

class FastKernel:
    def __init__(self, M, r, s, K, A=None, pcut=1e-18):
        self.M, self.K = M, K
        A = K + 40 if A is None else A
        al, be, lam = 1 - 2 * r, 2 * r, 1 - 2 * r - 2 * s
        det = np.zeros(K + 1)
        det[:3] = [al * be, al * al + be * be - lam * lam, al * be][: min(3, K + 1)]
        lgM = np.array([lgamma(M + 1) - lgamma(k + 1) - lgamma(M - k + 1) for k in range(K + 1)])
        # log det^p via powers computed with rescaling
        def mulphi(P, n):  # P holds coefficients of Phi^n truncated to a,b<=A ; returns Phi^(n+1)
            a = min(n, A) + 1
            na = min(n + 1, A) + 1
            Q = np.zeros((na, na, K + 1))
            Q[:a, :a, :] += al * P[:a, :a]
            Q[:a, :a, 1:] += be * P[:a, :a, :-1]
            Q[:a, 1:a + 1, :] += lam * P[:a, :na - 1] if a < na else 0
            if a == na:
                Q[:a, 1:, :] += lam * P[:a, :na - 1]
                Q[1:, :a, 1:] += lam * P[:na - 1, :a, :-1]
                Q[1:, 1:, :] += be * P[:na - 1, :na - 1]
                Q[1:, 1:, 1:] += al * P[:na - 1, :na - 1, :-1]
            else:
                Q[1:, :a, 1:] += lam * P[:, :, :-1]
                Q[1:, 1:, :] += be * P
                Q[1:, 1:, 1:] += al * P[..., :-1]
            return Q
        # sector weights for vacuum input: p_N = m_N * tr X_N(|D0><D0|), computed exactly-ish in logs:
        # for k=l=0 only t^0 terms: det^p -> (al*be)^p, Phi^N at z=0: (al + lam*zeta)(...)... use direct formula
        # X_N(|0><0|) = (al*be)^p * S_N(diag(al,be)) -> trace = (al*be)^p * sum_a al^(N-a) be^a
        self.sectors = []
        logs = []
        for N in range(M % 2, M + 1, 2):
            p = (M - N) // 2
            mult = comb(M, p) - (comb(M, p - 1) if p >= 1 else 0)
            tr = sum(al ** (N - a) * be ** a for a in range(N + 1))
            logs.append(np.log(float(mult)) + p * np.log(al * be) + np.log(tr))
        logs = np.array(logs)
        keepN = set(np.array(range(M % 2, M + 1, 2))[logs > (np.log(pcut) if pcut > 0 else -np.inf)].tolist())
        self.kept_weight = float(np.exp(logs[logs > (np.log(pcut) if pcut > 0 else -np.inf)]).sum())
        P = np.zeros((1, 1, K + 1)); P[0, 0, 0] = 1.0; n = 0
        dp = {}
        for N in range(M % 2, M + 1, 2):
            while n < N:
                P = mulphi(P, n); n += 1
                # rescale to avoid overflow: track log scale
            if N not in keepN:
                continue
            p = (M - N) // 2
            if p not in dp:
                d = np.eye(1, K + 1, 0)[0]
                # det^p by binary powering, truncated
                base, e = det.copy(), p
                while e:
                    if e & 1: d = np.convolve(d, base)[: K + 1]
                    base = np.convolve(base, base)[: K + 1]; e >>= 1
                dp[p] = d
            T = np.zeros((K + 1, K + 1))
            for k0 in range(K + 1):
                T[k0, k0:] = dp[p][: K + 1 - k0]
            na = P.shape[0]
            C = (P.reshape(-1, K + 1) @ T).reshape(na, na, K + 1)
            lgN = np.array([lgamma(N + 1) - lgamma(a + 1) - lgamma(N - a + 1) for a in range(na)])
            Aa = np.arange(na); D = Aa[:, None] - Aa[None, :]
            Kn = np.zeros_like(C); Lidx = np.zeros(C.shape, dtype=np.int32)
            for k in range(K + 1):
                L = k - D; ok = (L >= 0) & (L <= K); Lc = np.clip(L, 0, K)
                with np.errstate(over="ignore", invalid="ignore"):
                    val = C[:, :, k] * np.exp(-(0.5 * (lgN[:, None] + lgN[None, :]) + 0.5 * (lgM[k] + lgM[Lc])))
                Kn[:, :, k] = np.where(ok, val, 0.0)
                Lidx[:, :, k] = Lc
            mult = comb(M, p) - (comb(M, p - 1) if p >= 1 else 0)
            self.sectors.append((N, float(mult), Kn, Lidx))
