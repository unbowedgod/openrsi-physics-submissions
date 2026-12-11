"""Rigorous certificate of I_c > 0 for a rank-two symmetric-subspace input through n uses of the
BB84 or two-Pauli channel.  usage: python -I cert.py witness.json

Witness JSON:
  {"channel": "bb84" | "twopauli", "q": "num/den", "n": M,
   "vectors": [[ "num/den", ... ], [ ... ]]}     # Dicke amplitudes v_i[k], k = 0..K, dyadic rationals
State: rho = (sum_i |v_i><v_i|) / Z, Z = sum_i ||v_i||^2, where |D_k> are Dicke states of the
eigenbasis {|+i>, |-i>} of Pauli Y (|D_0> = |+i>^n) in the channel's ORIGINAL frame.  Equivalently,
after the frame change Y<->Z the channel is the phase-covariant Pauli channel pX = pY = r, pZ = s
(BB84: r = q(1-q), s = q^2; two-Pauli: r = q, s = 0) and |D_k> are computational Dicke states.

Method (all steps rigorous):
 1. Sector decomposition (Schur-Weyl): N^{(x)n}(rho) = (+)_N X_N (x) I_{m_N}, with
    X_N(|D_k><D_l|)_{ab} = [z^k w^l xi^a zeta^b] det(B)^{(n-N)/2} (<xi|B|zeta>)^N / sqrt(C(n,k)C(n,l)C(N,a)C(N,b)),
    B = N(|u><v|), u = (1,z), v = (1,w)  [Ahmed et al. arXiv:2609.39747, eq. (4), polynomial identity].
 2. The kernel coefficients are sums of products of NONNEGATIVE floats (checked: al, be, lam, c0, c1 > 0
    exactly), so each computed kernel entry has relative error <= gamma_d (Higham, standard model),
    d = rounding depth, plus an absolute underflow term.  The block entries X_ab = sum_k v_k v'_l Kn
    then have |error| <= gamma * sum_k |v_k v'_l| Kn  (computed and inflated).
 3. Each symmetric block A (balls) gets eigenvalue enclosures: V = approx eigenvectors, W = V^T A V
    and G = V^T V - I in arb; Weyl: |lambda_i(W) - d_(i)| <= ||W - diag(d)||_F; Ostrowski:
    lambda_i(W) = theta_i lambda_i(A), theta_i in [1-||G||_F, 1+||G||_F].  Lower ends clamped at 0 (PSD).
 4. S(X/tr X) = h/tau + log2(tau), h = -sum lambda log2 lambda bounded per eigenvalue interval; clamped
    to [0, log2 dim]. I_c = sum_N p_N (S_N(B) - S_N(RB)),  p_N = m_N tau_N / Z.
"""
import sys, json, time
import numpy as np
from fractions import Fraction
from math import comb
import flint
from flint import arb, arb_mat, ctx

ctx.prec = 160
U = 2.0 ** -53
ETA = 2.0 ** -1074

def gam(n):
    return n * U / (1 - n * U)

def parse(witness):
    ch = witness["channel"]; q = Fraction(witness["q"]); M = int(witness["n"])
    vs = []
    for vec in witness["vectors"]:
        fr = [Fraction(x) for x in vec]
        fl = np.array([float(x) for x in fr])
        assert all(Fraction(float(x)) == x for x in fr), "amplitudes must be exactly representable doubles"
        vs.append((fr, fl))
    assert len(vs) == 2
    assert 0 < q < Fraction(1, 2)
    if ch == "bb84":
        r, s = q * (1 - q), q * q
    elif ch == "twopauli":
        r, s = q, Fraction(0)
    else:
        raise ValueError(ch)
    return ch, q, M, r, s, vs

def f_bits_interval(lo, hi):
    """enclosure of f(x) = -x log2 x over x in [lo, hi] (0 <= lo <= hi), as (arb_lo, arb_hi) floats-as-arb"""
    def f(x):
        if x == 0:
            return arb(0)
        x = arb(x)
        return -x * x.log() / arb(2).log()
    inv_e = 1 / np.e
    a, b = f(lo), f(hi)
    lo_v = min(a.lower(), b.lower())
    if lo <= inv_e <= hi:
        hi_v = (arb(1) / arb(1).exp() / arb(2).log()).upper()
    else:
        hi_v = max(a.upper(), b.upper())
    return lo_v, hi_v

def eig_enclosure(Amid, Arad):
    """Amid: float symmetric matrix (midpoints), Arad: entrywise radius (>=0, float).
    Returns list of (lo, hi) floats enclosing the sorted eigenvalues of every symmetric A with
    |A - Amid| <= Arad entrywise, and lower ends clamped at 0."""
    n = Amid.shape[0]
    Amid = 0.5 * (Amid + Amid.T)  # exact? not necessarily -> account below
    w, V = np.linalg.eigh(Amid)
    A = arb_mat(n, n)
    Ab = arb_mat(Amid.tolist())
    # build ball matrix: mid = Amid, rad = Arad (+ symmetrisation rounding, covered by 2u|Amid|)
    R = np.maximum(Arad, Arad.T) + 2 * U * np.abs(Amid) + ETA
    Vm = arb_mat(V.tolist())
    W = Vm.transpose() * Ab * Vm
    # radius contribution: ||V^T Rad V||_F <= ||V||_2^2 ||Rad||_F ; ||V||_2^2 <= 1 + g
    Gm = Vm.transpose() * Vm
    gsq = arb(0)
    for i in range(n):
        for j in range(n):
            e = Gm[i, j] - (1 if i == j else 0)
            gsq += e * e
    g = gsq.sqrt().upper()
    g = float(arb(g).upper())
    assert g < 0.5
    radF = float(np.sqrt(np.sum(R.astype(np.float64) ** 2)) * (1 + 1e-12)) + ETA
    dmid = np.array([float(W[i, i].mid()) for i in range(n)])
    off = arb(0)
    for i in range(n):
        for j in range(n):
            e = W[i, j] - (dmid[i] if i == j else 0)
            off += e * e
    epsW = float(arb(off.sqrt().upper()).upper()) + radF * (1 + g) * (1 + 1e-12)
    d = np.sort(dmid)
    out = []
    for di in d:
        lo, hi = di - epsW, di + epsW
        lo = lo / (1 + g) if lo >= 0 else lo / (1 - g)
        hi = hi / (1 - g) if hi >= 0 else hi / (1 + g)
        # one ulp slack for the float divisions above
        lo = np.nextafter(np.nextafter(lo, -np.inf), -np.inf)
        hi = np.nextafter(np.nextafter(hi, np.inf), np.inf)
        out.append((max(lo, 0.0), max(hi, 0.0)))
    return out

def block_entropy(Amid, Arad, dim):
    """enclosure (lo, hi) of S(A/tr A) in bits; None if tau may vanish."""
    eigs = eig_enclosure(Amid, Arad)
    tau = arb(0)
    for i in range(dim):
        tau += arb(float(Amid[i, i])) + arb(0, float(Arad[i, i] + 2 * U * abs(Amid[i, i]) + ETA))
    if not tau.lower() > 0:
        return None, tau
    hlo = arb(0); hhi = arb(0)
    for lo, hi in eigs:
        a, b = f_bits_interval(lo, hi)
        hlo += arb(a); hhi += arb(b)
    ln2 = arb(2).log()
    tl, th = arb(tau.lower()), arb(tau.upper())
    # S = h/tau + log2 tau ; h >= 0
    S_lo = (arb(hlo.lower()) / th + tl.log() / ln2).lower()
    S_hi = (arb(hhi.upper()) / tl + th.log() / ln2).upper()
    S_lo = max(float(S_lo), 0.0)
    S_hi = min(float(arb(S_hi).upper()), float((arb(dim).log() / ln2).upper()))
    return (S_lo, S_hi), tau

def certify(witness, verbose=True):
    ch, q, M, r, s, vs = parse(witness)
    al, be, lam = 1 - 2 * r, 2 * r, 1 - 2 * r - 2 * s
    c0, c1 = al * be, al * al + be * be - lam * lam
    assert al > 0 and be > 0 and lam > 0 and c0 > 0 and c1 > 0
    alf, bef, lamf, c0f, c1f = (float(x) for x in (al, be, lam, c0, c1))
    K = max(len(v[0]) for v in vs) - 1
    vf = [np.pad(v[1], (0, K + 1 - len(v[1]))) for v in vs]
    vabs = [np.abs(v) for v in vf]
    Z = sum(sum(x * x for x in v[0]) for v in vs)
    det = np.zeros(K + 1); det[:3] = [c0f, c1f, c0f][: min(3, K + 1)]
    binM = [comb(M, k) for k in range(K + 1)]

    def mulphi(P):
        n = P.shape[0]
        Q = np.zeros((n + 1, n + 1, K + 1))
        Q[:n, :n, :] += alf * P
        Q[:n, :n, 1:] += bef * P[..., :-1]
        Q[:n, 1:, :] += lamf * P
        Q[1:, :n, 1:] += lamf * P[..., :-1]
        Q[1:, 1:, :] += bef * P
        Q[1:, 1:, 1:] += alf * P[..., :-1]
        return Q

    # det^p, sequential (depth 6 per power)
    dpow = [np.eye(1, K + 1, 0)[0]]
    for _ in range(M // 2 + 1):
        dpow.append(np.convolve(dpow[-1], det)[: K + 1])

    P = np.zeros((1, 1, K + 1)); P[0, 0, 0] = 1.0
    N = M % 2
    if N == 1:
        P = mulphi(P)
    Ic_lo = arb(0); Ic_hi = arb(0)
    Zarb = arb(Z.numerator) / arb(Z.denominator)
    log = []
    t0 = time.time()
    while N <= M:
        p = (M - N) // 2
        assert np.all(np.isfinite(P))
        T = np.zeros((K + 1, K + 1))
        for k0 in range(K + 1):
            T[k0, k0:] = dpow[p][: K + 1 - k0]
        C = (P.reshape(-1, K + 1) @ T).reshape(N + 1, N + 1, K + 1)
        binN = np.array([float(comb(N, a)) for a in range(N + 1)])
        nab = np.sqrt(binN[:, None] * binN[None, :])
        A_ = np.arange(N + 1); D = A_[:, None] - A_[None, :]
        depth_K = 8 * N + 6 * p + (K + 2) + 12
        depth_X = depth_K + K + 4
        eta_abs = ETA * 4.0 ** (N + 2) * (K + 5) ** 2 * 10
        X = {}; E = {}
        for (i, j) in [(0, 0), (0, 1), (1, 0), (1, 1)]:
            Xs = np.zeros((N + 1, N + 1)); Es = np.zeros((N + 1, N + 1))
            for k in range(K + 1):
                if vf[i][k] == 0:
                    continue
                L = k - D
                ok = (L >= 0) & (L <= K)
                Lc = np.clip(L, 0, K)
                nk = np.sqrt(float(binM[k]) * np.array([float(binM[l]) for l in range(K + 1)]))[Lc]
                Kn = np.where(ok, C[:, :, k] / nab / nk, 0.0)
                Xs += vf[i][k] * np.where(ok, vf[j][Lc], 0.0) * Kn
                Es += vabs[i][k] * np.where(ok, vabs[j][Lc], 0.0) * Kn
            X[(i, j)] = Xs
            E[(i, j)] = Es * (gam(depth_X) / (1 - gam(depth_K)) * 1.01) + eta_abs
        XB = X[(0, 0)] + X[(1, 1)]
        EB = E[(0, 0)] + E[(1, 1)] + 2 * U * np.abs(XB)
        Y = np.block([[X[(0, 0)], X[(0, 1)]], [X[(1, 0)], X[(1, 1)]]])
        EY = np.block([[E[(0, 0)], E[(0, 1)]], [E[(1, 0)], E[(1, 1)]]])
        SB, tauB = block_entropy(XB, EB, N + 1)
        SR, tauR = block_entropy(Y, EY, 2 * (N + 1))
        mult = comb(M, p) - (comb(M, p - 1) if p >= 1 else 0)
        # p_N enclosure (use tauB; tauR has the same true value)
        pN = arb(mult) * tauB / Zarb
        pN_hi = max(float(arb(pN.upper()).upper()), 0.0)
        pN_lo = max(float(arb(pN.lower()).lower()), 0.0)
        if SB is None or SR is None:
            dlo, dhi = -float(np.log2(2 * (N + 1))) - 1e-9, float(np.log2(N + 1)) + 1e-9
        else:
            dlo, dhi = SB[0] - SR[1], SB[1] - SR[0]
        # contribution p_N * d, p_N in [pN_lo, pN_hi]
        cands = [arb(pN_lo) * arb(dlo), arb(pN_lo) * arb(dhi), arb(pN_hi) * arb(dlo), arb(pN_hi) * arb(dhi)]
        Ic_lo += arb(min(c.lower() for c in cands)); Ic_hi += arb(max(c.upper() for c in cands))
        log.append((N, pN_hi, dlo, dhi))
        if verbose:
            print(f"  N={N:4d} p_N<={pN_hi:.3e}  dS in [{dlo:.15e}, {dhi:.15e}]  ({time.time()-t0:.0f}s)", file=sys.stderr, flush=True)
        P = mulphi(mulphi(P))
        N += 2
    lo, hi = float(Ic_lo.lower()), float(Ic_hi.upper())
    return lo, hi, dict(channel=ch, q=str(q), n=M, K=K)

if __name__ == "__main__":
    w = json.load(open(sys.argv[1]))
    t = time.time()
    lo, hi, info = certify(w, verbose="-q" not in sys.argv)
    ok = lo > 0
    print(json.dumps({"valid": bool(ok), "channel": info["channel"], "q": info["q"], "q_float": float(Fraction(info["q"])),
                      "n": info["n"], "K": info["K"], "Ic_bits_lower": lo, "Ic_bits_upper": hi,
                      "seconds": round(time.time() - t, 1),
                      "message": ("Certified I_c > 0" if ok else "NOT certified")}))
