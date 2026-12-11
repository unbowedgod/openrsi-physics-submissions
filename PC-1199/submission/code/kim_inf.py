"""Certified gap for ALL sigma >= sigma0 and ALL hbar at once (strong-disorder regime).

T' = O^{1/2} (W x conj W) O^{1/2}  (similar to T),  W = K U F(hbar),  F x conj F = D(hbar) = diag(exp(-2 i hbar q)).
Split each block space into K (q = 0, i.e. equal magnetizations) and K_perp. With U0 = (K U) x conj(K U):
    T'(sigma, hbar) = A + Delta,   A = P_K U0 P_K   (independent of sigma and hbar),
    Delta = D_s U0 D_h P_K + P_K U0 D_h D_s + D_s U0 D_h D_s,   D_s = O^{1/2} - P_K = diag(exp(-sigma^2 q^2), q != 0).
Entrywise |Delta_ij| <= |U0_ij| w_i^a w_j^b with w_j = exp(-sigma0^2 q_j^2) (q != 0), uniformly in sigma >= sigma0
and hbar. Similarity S = diag(X, I) with X ~ eigenvectors of A_KK; Gershgorin discs of S^{-1} T' S are bounded
using |U0| = |W1| x |W2| (Kronecker of absolute values) through cheap matrix-vector products.
"""
import numpy as np
import mpmath as mp
from kim_cert import imul, _infl, U_RND, TINY, chain_data, sector_bases, W_full, sector_W


def wvec(sigma0, q):
    """rigorous upper bounds of exp(-sigma0^2 q^2) (rounded up), 0 for q = 0 is NOT applied here"""
    s = mp.mpf(sigma0)
    qs = np.abs(q)
    out = np.zeros(len(q))
    cache = {}
    for i, qq in enumerate(qs):
        qq = int(qq)
        if qq not in cache:
            z = mp.exp(-s ** 2 * qq ** 2)
            cache[qq] = float(z) * (1 + 4 * U_RND) + 1e-300
        out[i] = cache[qq]
    return out


def _inf_with_basis(Am, Ar, X, nL, B1, B2, d1, d2, Kidx, Pidx, w, n_exact_plus, n_exact_minus,
                    cluster_tol, clus_rad_max, J=6):
    """X: columns 0..nL-1 approximate eigenvectors of A_KK (point discs); columns nL.. a basis of the
    complementary invariant subspace (one Feingold-Varga block, infinity norm); K_perp rows: point discs at 0."""
    nK = Am.shape[0]
    m = nK - nL

    def absU0_times(vfull):
        M = vfull.reshape(d1, d2)
        return ((B1 @ M) @ B2.T).ravel() * _infl(max(d1, d2)) ** 2 * (1 + 1e-12)

    R = np.linalg.inv(X)
    RXm, RXr = imul(R, None, X, None)
    Em = np.eye(nK) - RXm
    eps = float(np.max((np.abs(Em) + RXr + 2 * U_RND * np.abs(Em)).sum(axis=1)) * _infl(nK))
    del RXm, RXr, Em
    if not eps < 0.5:
        return dict(ok=False, certified=False, reason="eps=%g" % eps, nK=nK, nS=m)
    AXm, AXr = imul(Am, Ar, X, None)
    Cm, Cr = imul(R, None, AXm, AXr)
    del AXm, AXr
    aC = np.abs(Cm) + Cr
    vK = absU0_times(w)[Kidx]                       # row sums of |Delta_{K,Kperp}|
    rK = (np.abs(R) @ vK) * _infl(nK)               # row sums of |R Delta_{K,Kperp}|
    normM = float(np.max(aC.sum(axis=1) * _infl(nK) + rK))
    Fn = eps / (1 - eps) * normM * (1 + 4 * U_RND)
    cen = np.diag(Cm)[:nL].copy()
    offC = aC[:nL].copy()
    offC[np.arange(nL), np.arange(nL)] = 0.0
    radK = (offC.sum(axis=1) * _infl(nK) + np.diag(Cr)[:nL] + rK[:nL] + Fn) * (1 + 4 * U_RND) + TINY
    del offC
    # K_perp rows (centre 0)
    xs = np.zeros(d1 * d2)
    xs[Kidx] = np.abs(X).sum(axis=1) * _infl(nK)
    radP = (w * (absU0_times(xs) + absU0_times(w)))[Pidx] * (1 + 8 * U_RND) + TINY
    rP = float(radP.max()) if len(radP) else 0.0
    r_S = 0.0
    info = {}
    if m > 0:
        eta = (float(aC[nL:, :nL].max(axis=0).sum()) if nL else 0.0) * _infl(nL + 1) \
              + float(rK[nL:].sum()) * _infl(m) + m * Fn
        Pm, Pr = Cm[nL:, nL:].copy(), Cr[nL:, nL:].copy()
        N2 = [float(np.max((np.abs(Pm) + Pr).sum(axis=1)) * _infl(m))]
        for _ in range(J):
            Pm, Pr = imul(Pm, Pr, Pm, Pr)
            N2.append(float(np.max((np.abs(Pm) + Pr).sum(axis=1)) * _infl(m)))
        del Pm, Pr
        p = 2 ** J

        def Nk(k):
            v, b = 1.0, 0
            while k:
                if k & 1:
                    v *= N2[b]
                k >>= 1; b += 1
            return v * (1 + 1e-12)

        Nks = [Nk(k) for k in range(p)]
        r_S = None
        for r in np.arange(0.01, 1.0001, 0.0025):
            if N2[J] >= r ** p * (1 - 1e-12):
                continue
            G = sum(Nks[k] / r ** (k + 1) for k in range(p)) / (1 - N2[J] / r ** p) * (1 + 1e-12)
            if Fn * G >= 1:
                continue
            if G / (1 - Fn * G) * (1 + 1e-12) * eta < 1:
                r_S = float(r)
                break
        info = dict(eta_S=eta, normsC_SS_pow2=N2)
        if r_S is None:
            return dict(ok=False, certified=False, reason="S-block bound failed", nK=nK, nS=m, eps=eps, **info)
    del aC, Cm, Cr
    mod = np.abs(cen)
    up = (mod + radK) * (1 + 4 * U_RND)
    lo = (mod - radK) * (1 - 4 * U_RND)
    plus = np.where(np.abs(cen - 1) < cluster_tol)[0]
    minus = np.where(np.abs(cen + 1) < cluster_tol)[0]
    other = np.setdiff1d(np.arange(nL), np.concatenate([plus, minus]))
    rho_other = max(float(up[other].max()) if len(other) else 0.0, rP, r_S)
    clus = np.concatenate([plus, minus])
    clus_ok = True
    if len(clus):
        clus_ok = bool((radK[clus].max() < clus_rad_max) and (lo[clus].min() > rho_other))
    res = dict(ok=True, n=d1 * d2, nK=nK, nS=m, r_S=r_S, eps=eps, Fn=Fn,
               maxradK=float(radK.max()) if nL else 0.0, radPerp=rP,
               n_plus=len(plus), n_minus=len(minus), clusters_isolated=clus_ok,
               counts_match=(len(plus) == n_exact_plus) and (len(minus) == n_exact_minus),
               rho_upper=rho_other, **info)
    res["rho_lower"] = 0.0
    if len(other):
        j = int(other[np.argmax(lo[other])])
        comp = {j}; frontier = [j]
        while frontier:
            i = frontier.pop()
            nb = np.where(np.abs(cen - cen[i]) <= (radK + radK[i]) * (1 + 4 * U_RND))[0]
            for qq in nb:
                qq = int(qq)
                if qq not in comp:
                    comp.add(qq); frontier.append(qq)
        lo_c = float(lo[sorted(comp)].min())
        if lo_c > max(rP, r_S):            # disjoint from K_perp discs and from the S-block set
            res["rho_lower"] = lo_c
        res["top_component"] = len(comp)
    res["certified"] = bool(clus_ok and res["counts_match"] and rho_other < 1)
    return res


def certify_block_inf(W1, W1r, W2, W2r, m1, m2, sigma0, n_exact_plus, n_exact_minus, cluster_tol=1e-6,
                      clus_rad_max=1e-3):
    d1, d2 = W1.shape[0], W2.shape[0]
    q = ((m1[:, None] - m2[None, :]) // 2).ravel()
    Kidx = np.where(q == 0)[0]
    Pidx = np.where(q != 0)[0]
    i1, j1 = Kidx // d2, Kidx % d2
    Am = W1[np.ix_(i1, i1)] * W2.conj()[np.ix_(j1, j1)]
    aW1, aW2 = np.abs(W1), np.abs(W2)
    Ar = (aW1[np.ix_(i1, i1)] * W2r[np.ix_(j1, j1)] + W1r[np.ix_(i1, i1)] * aW2[np.ix_(j1, j1)]
          + W1r[np.ix_(i1, i1)] * W2r[np.ix_(j1, j1)] + 3 * U_RND * np.abs(Am)) * _infl(1) + TINY
    B1 = aW1 + W1r
    B2 = aW2 + W2r
    w = np.zeros(d1 * d2)
    w[Pidx] = wvec(sigma0, q[Pidx])
    lam, X = np.linalg.eig(Am)
    nonclu = (np.abs(lam - 1) > cluster_tol) & (np.abs(lam + 1) > cluster_tol)
    rho_num = float(np.abs(lam[nonclu]).max()) if nonclu.any() else 0.0
    args = (B1, B2, d1, d2, Kidx, Pidx, w, n_exact_plus, n_exact_minus, cluster_tol, clus_rad_max)
    res = _inf_with_basis(Am, Ar, X, len(Kidx), *args)
    res["method"] = "point"
    good = res.get("certified") and res["rho_upper"] - rho_num < 1e-3
    if not good:
        import scipy.linalg as sla
        lam2, VL, VR = sla.eig(Am, left=True, right=True)
        a2 = np.abs(lam2)
        for frac in (0.5, 0.65, 0.8, 0.9):
            L = np.where(a2 >= frac * rho_num)[0]
            if len(L) == len(Kidx):
                continue
            Qf, _ = np.linalg.qr(VL[:, L], mode="complete")
            Xs = np.concatenate([VR[:, L], Qf[:, len(L):]], axis=1)
            del Qf
            r2 = _inf_with_basis(Am, Ar, Xs, len(L), *args)
            r2["method"] = "split(%.2f)" % frac
            r2["first_attempt"] = res.get("reason", "rho_upper %.3g" % res.get("rho_upper", 9))
            if r2.get("certified") and (not res.get("certified") or r2["rho_upper"] < res["rho_upper"]):
                res = r2
                if r2["rho_upper"] - rho_num < 1e-3:
                    break
    res["num_rho_inf"] = rho_num
    return res
