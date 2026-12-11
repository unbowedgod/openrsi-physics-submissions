"""Certified spectral gap of the BKP dual transfer matrix (self-dual kicked Ising, second moment).

T = (W x conj W) O_sigma on (C^2)^{x t} x (C^2)^{x t},
W = exp(-i pi/4 M_x) U exp(-i hbar M_z),  U = diag((-1)^{#domain walls/2}),
O_sigma = exp(-(sigma^2/2) (M_z x 1 - 1 x M_z)^2).
(Any sign choice |J| = |b| = pi/4 gives a matrix similar to this one; see log.md.)

Block decomposition: left and right dihedral (D_t) actions commute with T. For sector labels
l1, l2 (irreps of D_t, 2-dim irreps represented by their momentum-k subspace) the block is
    T_{l1,l2} = (W_l1 x conj(W_l2)) diag(o),   W_l = V_l^+ W V_l.

Certification (all in midpoint-radius complex disc arithmetic with a-priori rounding bounds):
X = numerical eigenvectors, R ~ X^{-1}; C = R T X enclosed; E = I - R X enclosed, eps = ||E||_inf < 1.
X^{-1} T X = (I - E)^{-1} C = C + F, ||F||_inf <= eps/(1-eps) ||C||_inf.  Gershgorin on C + F.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np
import mpmath as mp

mp.mp.dps = 60
U_RND = 2.0 ** -53          # unit roundoff
TINY = 1e-290               # absolute slack for underflow


# ---------------------------------------------------------------- disc arithmetic
def _infl(n):
    """factor covering rounding in nonnegative sums/products of length n (and abs())"""
    return 1.0 + 8.0 * (n + 4) * U_RND


def imul(Am, Ar, Bm, Br):
    """Enclosure of {A B : |A-Am|<=Ar, |B-Bm|<=Br} (entrywise complex discs). Ar/Br may be None."""
    n = Am.shape[1]
    Cm = Am @ Bm
    aA = np.abs(Am)
    aB = np.abs(Bm)
    S = aA @ aB
    rad = (4.0 * (n + 2) * U_RND) * S
    del S
    if Br is not None:
        rad += aA @ Br
    if Ar is not None:
        rad += Ar @ (aB + (Br if Br is not None else 0.0))
    rad *= _infl(n)
    rad += TINY
    return Cm, rad


# ---------------------------------------------------------------- spin chain pieces
def popcount(a):
    return np.array([bin(int(x)).count("1") for x in a], dtype=np.int64)


def chain_data(t):
    N = 1 << t
    s = np.arange(N, dtype=np.int64)
    mask = N - 1
    shift = ((s << 1) | (s >> (t - 1))) & mask if t > 1 else s.copy()   # Pi |s> = |shift[s]>
    rev = np.zeros(N, dtype=np.int64)
    for tau in range(t):
        rev |= ((s >> tau) & 1) << (t - 1 - tau)                        # R |s> = |rev[s]>
    mz = t - 2 * popcount(s)                                             # bit 1 = spin down
    # domain walls on the periodic chain
    nb = ((s ^ shift) & mask)
    ndw = popcount(nb) if t > 1 else np.zeros(N, dtype=np.int64)
    if t == 1:
        ndw = np.zeros(N, dtype=np.int64)
    u = np.where((ndw // 2) % 2 == 0, 1, -1).astype(np.int64)
    return dict(N=N, s=s, shift=shift, rev=rev, mz=mz, u=u)


def orbits(t, cd):
    N = cd["N"]
    seen = np.zeros(N, dtype=bool)
    orbs = []
    for r in range(N):
        if seen[r]:
            continue
        o = [r]
        x = int(cd["shift"][r])
        while x != r:
            o.append(x)
            x = int(cd["shift"][x])
        for y in o:
            seen[y] = True
        orbs.append(o)          # o[n] = Pi^n r
    return orbs


def _mp_entry(k, n, t, p, extra=1):
    """exp(-2 pi i k n / t) / sqrt(p * extra) as (complex128, radius)"""
    z = mp.expjpi(mp.mpf(-2 * k * n) / t) / mp.sqrt(mp.mpf(p * extra))
    zc = complex(float(z.real), float(z.imag))
    err = abs(z - mp.mpc(zc.real, zc.imag))
    return zc, float(err) * 1.01 + 1e-40


def sector_bases(t, cd=None):
    """Return list of labels and dict label -> (V_mid (N x d), V_rad, mz of columns, kind).
    labels: ('k', k) for 0<k<t/2 (2-dim irreps, momentum-k representative), ('0', +1/-1),
    ('h', +1/-1) for k=t/2 (t even). Pi v = exp(2 pi i k / t) v for a momentum-k vector."""
    if cd is None:
        cd = chain_data(t)
    N = cd["N"]
    orbs = orbits(t, cd)
    orb_of = {}
    for i, o in enumerate(orbs):
        for n, x in enumerate(o):
            orb_of[x] = (i, n)
    out = {}

    def new():
        return [], [], []

    # 2-dim irreps
    for k in range(1, (t + 1) // 2):
        if 2 * k == t:
            continue
        cols, rads, mzs = new()
        for o in orbs:
            p = len(o)
            if (k * p) % t:
                continue
            v = np.zeros(N, complex)
            rv = np.zeros(N)
            for n, x in enumerate(o):
                v[x], rv[x] = _mp_entry(k, n, t, p)
            cols.append(v); rads.append(rv); mzs.append(cd["mz"][o[0]])
        out[("k", k)] = (np.array(cols).T, np.array(rads).T, np.array(mzs), "2d")
    # 1-dim irreps: k = 0 and k = t/2
    ks = [("0", 0)] + ([("h", t // 2)] if t % 2 == 0 else [])
    for tag, k in ks:
        for par in (+1, -1):
            cols, rads, mzs = new()
            done = set()
            for i, o in enumerate(orbs):
                p = len(o)
                if (k * p) % t or i in done:
                    continue
                # R v_o : R Pi^n r = Pi^{-n} R r
                j_orb, j = orb_of[int(cd["rev"][o[0]])]
                if j_orb == i:
                    # same orbit: R v = (+-1)^j v  (k=0: +1; k=t/2: (-1)^j)
                    sgn = 1 if k == 0 else (-1) ** j
                    done.add(i)
                    if sgn != par:
                        continue
                    v = np.zeros(N, complex); rv = np.zeros(N)
                    for n, x in enumerate(o):
                        v[x], rv[x] = _mp_entry(k, n, t, p)
                    cols.append(v); rads.append(rv); mzs.append(cd["mz"][o[0]])
                else:
                    done.add(i); done.add(j_orb)
                    # v_o and R v_o, combine (v_o + par * R v_o)/sqrt 2
                    v = np.zeros(N, complex); rv = np.zeros(N)
                    for n, x in enumerate(o):
                        z, e = _mp_entry(k, n, t, p, extra=2)
                        v[x] += z; rv[x] += e
                        y = int(cd["rev"][x])       # R |Pi^n r>, coefficient exp(-2 pi i k n/t)
                        v[y] += par * z; rv[y] += e
                    cols.append(v); rads.append(rv); mzs.append(cd["mz"][o[0]])
            if cols:
                out[(tag, par)] = (np.array(cols).T, np.array(rads).T, np.array(mzs), "1d")
    labels = sorted(out.keys(), key=lambda L: ({"0": 0, "k": 1, "h": 2}[L[0]], -L[1] if L[0] != "k" else L[1]))
    return labels, out


def W_full(t, hbar, cd=None):
    """W = exp(-i pi/4 M_x) U exp(-i hbar M_z) on 2^t, as (mid, rad). hbar given as a string/mpf."""
    if cd is None:
        cd = chain_data(t)
    N = cd["N"]
    hb = mp.mpf(hbar)
    fm = {}
    for m in range(-t, t + 1):
        z = mp.expj(-hb * m)
        zc = complex(float(z.real), float(z.imag))
        fm[m] = (zc, float(abs(z - mp.mpc(zc.real, zc.imag))) * 1.01 + 1e-40)
    f = np.array([fm[int(m)][0] for m in cd["mz"]])
    fr = np.array([fm[int(m)][1] for m in cd["mz"]])
    c = mp.mpf(2) ** (mp.mpf(-t) / 2)
    cf = float(c)
    cerr = float(abs(c - cf)) * 1.01 + 1e-40
    s = cd["s"]
    d = popcount((s[:, None] ^ s[None, :]).ravel()).reshape(N, N)
    ph = np.array([1, -1j, -1, 1j])[d % 4]                      # (-i)^d, exact
    col = cd["u"] * f                                           # u_{s'} f_{s'}: exact sign times f
    Wm = cf * ph * col[None, :]
    Wr = (cf * (fr + 4 * U_RND)[None, :] + cerr * 1.01) * np.ones((N, 1))
    return Wm, Wr


def sector_W(Wm, Wr, V, Vr):
    """W_l = V^+ W V enclosure"""
    A, Ar = imul(Wm, Wr, V, Vr)
    return imul(V.conj().T, Vr.T, A, Ar)


def o_factor(sigma, dq):
    """exp(-2 sigma^2 q^2) for q = dm/2, rigorous (mid, rad)"""
    sg = sigma if isinstance(sigma, mp.mpf) else mp.mpf(sigma)
    aq = np.abs(np.asarray(dq, dtype=np.int64))
    qmax = int(aq.max()) if aq.size else 0
    mid = np.zeros(qmax + 1)
    rad = np.zeros(qmax + 1)
    for q in range(qmax + 1):
        z = mp.exp(-2 * sg ** 2 * q ** 2)
        zf = float(z)
        mid[q] = zf
        rad[q] = float(abs(z - zf)) * 1.01 + 1e-300
    return mid[aq], rad[aq]


def block_T(W1, W1r, W2, W2r, mz1, mz2, sigma, sym=True):
    """Enclosure of the block, entries in row-major pair order (a, b).
    sym=False: T  = (W1 x conj W2) diag(o)
    sym=True : T' = diag(sqrt o) (W1 x conj W2) diag(sqrt o) = O^{1/2} T O^{-1/2}  (exactly similar,
               same spectrum; unimodular eigenvectors lie in the O = 1 subspace and are unchanged)."""
    Km = np.kron(W1, W2.conj())
    a1, a2 = np.abs(W1), np.abs(W2)
    Kr = np.kron(a1, W2r) + np.kron(W1r, a2) + np.kron(W1r, W2r) + 3 * U_RND * np.kron(a1, a2)
    del a1, a2
    dq = (mz1[:, None] - mz2[None, :]).ravel() // 2
    if not sym:
        om, orr = o_factor(sigma, dq)
        Tm = Km * om[None, :]
        Tr = (Kr * (om + orr)[None, :] + np.abs(Km) * orr[None, :] + 2 * U_RND * np.abs(Tm)) * _infl(1) + TINY
        return Tm, Tr
    # sqrt(o) = exp(-sigma^2 q^2) = o_factor at sigma/sqrt(2)
    sg = mp.mpf(sigma) / mp.sqrt(2)
    sm, sr = o_factor(sg, dq)
    Tm = (sm[:, None] * Km) * sm[None, :]
    # |s1 K s2 - s1~ K~ s2~| <= rounding + Kr (s1+r1)(s2+r2) + |K| (r1 (s2+r2) + s1 r2)
    S1 = (sm + sr)
    Tr = (Kr * S1[:, None] * S1[None, :] + np.abs(Km) * (sr[:, None] * S1[None, :] + sm[:, None] * sr[None, :])
          + 3 * U_RND * np.abs(Tm)) * _infl(1) + TINY
    return Tm, Tr


# ---------------------------------------------------------------- certification
def _inf_norm_up(Mm, Mr):
    return float(np.max((np.abs(Mm) + Mr).sum(axis=1)) * _infl(Mm.shape[1])) if Mm.size else 0.0


def _cert_with_basis(Tm, Tr, X, nL, n_exact_plus, n_exact_minus, cluster_tol, J=6):
    """Columns 0..nL-1 of X: approximate eigenvectors (point Gershgorin discs).
    Columns nL..n-1: basis of the complementary invariant subspace, treated as ONE block
    (Feingold-Varga block Gershgorin, infinity norm); its inclusion set is bounded through
    rigorous norms of powers of the block (Neumann series for the resolvent)."""
    n = Tm.shape[0]
    m = n - nL
    R = np.linalg.inv(X)
    RXm, RXr = imul(R, None, X, None)
    Em = np.eye(n) - RXm
    Er = RXr + 2 * U_RND * np.abs(Em) + TINY
    del RXm, RXr
    eps = float(np.max((np.abs(Em) + Er).sum(axis=1)) * _infl(n))
    del Em, Er
    if not eps < 0.5:
        return dict(ok=False, certified=False, reason="eps=%g" % eps, eps=eps, n=n, nS=m)
    TXm, TXr = imul(Tm, Tr, X, None)
    Cm, Cr = imul(R, None, TXm, TXr)
    del TXm, TXr, R
    aC = np.abs(Cm) + Cr
    normC = float(np.max(aC.sum(axis=1)) * _infl(n))
    Fn = eps / (1 - eps) * normC * (1 + 4 * U_RND)
    # point discs for rows 0..nL-1
    cen = np.diag(Cm)[:nL].copy()
    rowsL = aC[:nL].copy()
    rowsL[np.arange(nL), np.arange(nL)] = 0.0
    rad = (rowsL.sum(axis=1) * _infl(n) + np.diag(Cr)[:nL] + Fn) * (1 + 4 * U_RND) + TINY
    del rowsL
    r_S = 0.0
    info_S = {}
    if m > 0:
        # eta_S = sum_{j < nL} max_{i >= nL} |B_ij|  (+ m*Fn for the F part)
        eta = float(aC[nL:, :nL].max(axis=0).sum() * _infl(nL) + m * Fn) if nL > 0 else m * Fn
        Pm, Pr = Cm[nL:, nL:].copy(), Cr[nL:, nL:].copy()
        N2 = [_inf_norm_up(Pm, Pr)]               # N2[j] >= ||C_SS^(2^j)||
        for _ in range(J):
            Pm, Pr = imul(Pm, Pr, Pm, Pr)
            N2.append(_inf_norm_up(Pm, Pr))
        del Pm, Pr
        p = 2 ** J

        def Nk(k):
            if k == 0:
                return 1.0
            v = 1.0
            b = 0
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
            GB = G / (1 - Fn * G) * (1 + 1e-12)
            if GB * eta < 1:
                r_S = float(r)
                break
        info_S = dict(eta=eta, normsC_SS_pow2=N2)
        if r_S is None:
            return dict(ok=False, certified=False, reason="S-block bound failed", eps=eps, n=n, nS=m, **info_S)
    del aC, Cm, Cr
    mod = np.abs(cen)
    up = (mod + rad) * (1 + 4 * U_RND)
    lo = (mod - rad) * (1 - 4 * U_RND)
    plus = np.where(np.abs(cen - 1) < cluster_tol)[0]
    minus = np.where(np.abs(cen + 1) < cluster_tol)[0]
    other = np.setdiff1d(np.arange(nL), np.concatenate([plus, minus]))
    rho_other = max(float(up[other].max()) if len(other) else 0.0, r_S)
    clus = np.concatenate([plus, minus])
    clus_ok = True
    if len(clus):
        clus_ok = bool((rad[clus].max() < cluster_tol) and (lo[clus].min() > rho_other))
    res = dict(ok=True, n=n, nS=m, r_S=r_S, eps=eps, normC=normC, Fn=Fn,
               maxrad=float(rad.max()) if nL else 0.0,
               maxrad_top=float(rad[other][np.argsort(-mod[other])[:20]].max()) if len(other) else 0.0,
               n_plus=len(plus), n_minus=len(minus), clusters_isolated=clus_ok,
               counts_match=(len(plus) == n_exact_plus) and (len(minus) == n_exact_minus),
               rho_upper=rho_other, **info_S)
    # lower bound for the largest non-unimodular modulus: connected component of the top disc
    res["rho_lower"] = 0.0
    res["top_component"] = 0
    res["top_center"] = None
    if len(other):
        j = int(other[np.argmax(lo[other])])
        comp = {j}
        frontier = [j]
        while frontier:
            i = frontier.pop()
            nb = np.where(np.abs(cen - cen[i]) <= (rad + rad[i]) * (1 + 4 * U_RND))[0]
            for q in nb:
                q = int(q)
                if q not in comp:
                    comp.add(q); frontier.append(q)
        comp = np.array(sorted(comp))
        lo_c = float(lo[comp].min())
        if lo_c > r_S:                      # component disjoint from the S-block inclusion set
            res["rho_lower"] = lo_c
        res["top_component"] = len(comp)
        res["top_center"] = complex(cen[j])
    res["certified"] = bool(res["ok"] and clus_ok and res["counts_match"])
    return res


def gershgorin_certify(Tm, Tr, n_exact_plus=0, n_exact_minus=0, cluster_tol=1e-6):
    """Rigorous enclosure of the spectrum of every matrix in the enclosure (Tm, Tr):
    1) plain: X = all right eigenvectors;  2) fallback if 1) fails: split off the eigenvalues
    below a threshold into one invariant-subspace block (orthonormal basis)."""
    n = Tm.shape[0]
    lam, X = np.linalg.eig(Tm)
    a = np.abs(lam)
    nonclu = (np.abs(lam - 1) > cluster_tol) & (np.abs(lam + 1) > cluster_tol)
    rho_num = float(a[nonclu].max()) if nonclu.any() else 0.0
    res = _cert_with_basis(Tm, Tr, X, n, n_exact_plus, n_exact_minus, cluster_tol)
    res["method"] = "point"
    good = res.get("certified") and res["rho_upper"] - rho_num < 1e-4
    if not good:
        import scipy.linalg as sla
        lam2, VL, VR = sla.eig(Tm, left=True, right=True)
        a2 = np.abs(lam2)
        nonclu2 = (np.abs(lam2 - 1) > cluster_tol) & (np.abs(lam2 + 1) > cluster_tol)
        rho2 = float(a2[nonclu2].max()) if nonclu2.any() else 0.0
        for frac in (0.5, 0.65, 0.8, 0.9, 0.95):
            L = np.where(a2 >= frac * rho2)[0]
            if len(L) == n:
                continue
            Qf, _ = np.linalg.qr(VL[:, L], mode="complete")
            Xs = np.concatenate([VR[:, L], Qf[:, len(L):]], axis=1)
            del Qf
            r2 = _cert_with_basis(Tm, Tr, Xs, len(L), n_exact_plus, n_exact_minus, cluster_tol)
            r2["method"] = "split(%.2f)" % frac
            r2["first_attempt"] = res.get("reason", "rho gap %.2e" % (res.get("rho_upper", 9) - rho_num))
            if r2.get("certified"):
                res = r2
                if r2["rho_upper"] - rho_num < 1e-4:
                    break
    res["lam"] = lam
    res["num_rho"] = rho_num
    return res
