"""Exact (float64) coherent information of rank-two symmetric-subspace inputs
through M uses of a phase-covariant qubit Pauli channel (pX = pY = r, pZ = s).

Frame: BB84 (independent X/Z flips, q) relabelled Y<->Z  -> r = q(1-q), s = q^2.
       two-Pauli (X, Z each q) relabelled Y<->Z            -> r = q,      s = 0.
The relabelling is the Clifford frame change Y<->Z (up to a sign), so I_c is unchanged.

Sector blocks: X_N(|D_k><D_l|)_{ab} = [z^k w^l xi^a zeta^b] det(B)^{(M-N)/2} (<xi|B|zeta>)^N
               / sqrt(C(M,k) C(M,l) C(N,a) C(N,b)),   B = N(|u><v|), u=(1,z), v=(1,w).
Phase covariance: charge k-l = a-b, so w is set to 1 and only z (= t) is tracked.
"""
import numpy as np
from math import comb, lgamma, log

def channel_params(kind, q):
    if kind == "bb84":
        return q * (1 - q), q * q
    if kind == "twopauli":
        return q, 0.0
    raise ValueError(kind)

def sector_blocks(M, r, s, psis, K=None):
    """Yield (N, mult, {(i,j): X_N(|psi_i><psi_j|)}) for every sector N.
    psis: list of real Dicke-amplitude vectors (length <= M+1), support in 0..K."""
    al, be = 1 - 2 * r, 2 * r
    lam = 1 - 2 * r - 2 * s
    if K is None:
        K = max(len(p) for p in psis) - 1
    psis = [np.pad(np.asarray(p, float), (0, K + 1 - len(p))) for p in psis]
    det = np.zeros(K + 1)
    det[:3] = [al * be, al * al + be * be - lam * lam, al * be][: min(3, K + 1)]
    # det^p truncated, p = 0 .. M//2
    dpow = [np.zeros(K + 1)]
    dpow[0][0] = 1.0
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
        D = A[:, None] - A[None, :]            # a - b
        normab = 0.5 * (lgN[:, None] + lgN[None, :])
        out = {}
        for i in range(len(psis)):
            for j in range(i, len(psis)):
                X = np.zeros((N + 1, N + 1))
                for k in range(K + 1):
                    if psis[i][k] == 0:
                        continue
                    L = k - D
                    ok = (L >= 0) & (L <= K)
                    Lc = np.clip(L, 0, K)
                    w = np.where(ok, psis[j][Lc], 0.0)
                    lognorm = normab + 0.5 * (lgM[k] + lgM[Lc])
                    X += psis[i][k] * w * C[:, :, k] * np.exp(-lognorm)
                out[(i, j)] = X
        mult = comb(M, p) - (comb(M, p - 1) if p >= 1 else 0)
        yield N, mult, out
        P = mulphi(mulphi(P))
        N += 2

def _ent(evals):
    e = evals[evals > 1e-300]
    return -float(np.sum(e * np.log2(e)))

def coherent_info(M, r, s, psis, weights, K=None, return_trace=False):
    """I_c in bits for rho = sum_i w_i |psi_i><psi_i| (psi_i orthonormal Dicke vectors)."""
    SB = SRB = tr = 0.0
    n = len(psis)
    for N, mult, X in sector_blocks(M, r, s, psis, K):
        XB = sum(weights[i] * X[(i, i)] for i in range(n))
        dim = N + 1
        Y = np.zeros((n * dim, n * dim))
        for i in range(n):
            for j in range(n):
                blk = X[(i, j)] if i <= j else X[(j, i)].T
                Y[i * dim:(i + 1) * dim, j * dim:(j + 1) * dim] = np.sqrt(weights[i] * weights[j]) * blk
        eb = np.linalg.eigvalsh(XB)
        er = np.linalg.eigvalsh(Y)
        SB += mult * _ent(eb)
        SRB += mult * _ent(er)
        tr += mult * float(np.trace(XB))
    return (SB - SRB, tr) if return_trace else SB - SRB
