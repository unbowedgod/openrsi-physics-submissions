"""R2: independent re-implementations (does not import cw.py).

R2a  Nastula & Gross (2015) replica: 30-day sampling, Wilson (1985) discrete deconvolution
     chi(t - D/2) = i exp(-i sigma D/2) / (sigma D) * [p(t) - exp(i sigma D) p(t - D)],
     seasonal harmonics 1..8 cpy removed, power of (chi_obs - chi_geo) in the Chandler band by
     sine multitapers (Riedel & Sidorenko 1995), brute-force grid T 420-450 (0.1 d),
     Q 10-2000 (step 1).
R2b  Frequency-domain transfer function: multitaper cross-spectral estimate of
     H(f) = S_p,chi / S_chi,chi in the band, fitted by weighted LS to alpha*sigma/(sigma - omega)
     (Berkson-consistent, PM-domain analogue).

Usage: python -I scripts/r2.py <daily.npz> [y0 y1]
"""
import sys
import numpy as np

YEAR = 365.25
COMPS = ["AAM_mass", "AAM_motion", "OAM_mass", "OAM_motion", "HAM_mass", "SLAM_mass"]


def grid30(path, y0, y1, comps, D=30):
    z = np.load(path)
    mjd = z["mjd"]
    p_all = np.r_[z["p"], z["p_end"]]
    chi_all = sum(z[c] for c in comps)
    a = int(round(51544 + (y0 - 2000) * YEAR)) - mjd[0]
    b = int(round(51544 + (y1 - 2000) * YEAR)) - mjd[0]
    n = (min(b, len(mjd)) - a) // D
    p = p_all[a:a + n * D + 1:D]                       # pole at block edges (no interpolation needed)
    chi = chi_all[a:a + n * D].reshape(n, D).mean(1)   # model excitation, interval means
    t = (np.arange(n) + 0.5) * D                       # midpoints
    return t, p, chi


def harm_proj(t, nh=8):
    cols = [np.ones_like(t), t / t.max(), (t / t.max()) ** 2]
    for k in range(1, nh + 1):
        cols += [np.cos(2 * np.pi * k * t / YEAR), np.sin(2 * np.pi * k * t / YEAR)]
    q, _ = np.linalg.qr(np.array(cols).T)
    return lambda v: v - q @ (q.T @ v)


def sine_tapers(n, K):
    j = np.arange(1, n + 1)
    return np.array([np.sqrt(2 / (n + 1)) * np.sin(np.pi * k * j / (n + 1)) for k in range(1, K + 1)])


def r2a(path, y0, y1, comps=COMPS, band=(0.35, 1.36), K=5, D=30):
    t, p, chi = grid30(path, y0, y1, comps, D)
    P = harm_proj(t)
    u1, u0, g = P(p[1:]), P(p[:-1]), P(chi)
    n = len(t)
    f = np.fft.fftfreq(n, d=D / YEAR)
    m = (f >= band[0]) & (f <= band[1])
    tap = sine_tapers(n, K)
    F = [np.fft.fft(tap * v, axis=1)[:, m].ravel() for v in (u1, u0, g)]
    M = np.array(F)                                        # 3 x N
    G = M.conj() @ M.T                                     # Gram: power = c^H G c
    Ts = np.arange(420.0, 450.0 + 1e-9, 0.1)
    Qs = np.arange(10.0, 2001.0, 1.0)
    TT, QQ = np.meshgrid(Ts, Qs, indexing="ij")
    sig = 2 * np.pi / TT * (1 + 0.5j / QQ)
    A = 1j * np.exp(-0.5j * sig * D) / (sig * D)
    c = np.stack([A, -A * np.exp(1j * sig * D), -np.ones_like(A)], -1)   # chi_obs - chi_geo
    pw = np.einsum("...i,ij,...j->...", c.conj(), G, c).real
    i, j = np.unravel_index(np.argmin(pw), pw.shape)
    return Ts[i], Qs[j], pw


def r2b_xspec(path, y0, y1, comps=COMPS, band=(0.35, 1.36), K=7, D=10):
    """Smoothed cross-spectral transfer-function fit. KEPT AS A NEGATIVE CONTROL: the multitaper
    bandwidth (~(K+1)/(2N) cycles/sample) is far wider than the resonance width f_c/Q, so the
    smoothed H is broadened and Q comes out strongly biased low."""
    from scipy.optimize import least_squares
    t, p, chi = grid30(path, y0, y1, comps, D)
    P = harm_proj(t)
    pm, g = P(0.5 * (p[1:] + p[:-1])), P(chi)
    n = len(t)
    f = np.fft.fftfreq(n, d=D / YEAR)
    m = (f >= band[0]) & (f <= band[1])
    tap = sine_tapers(n, K)
    Pk, Xk = np.fft.fft(tap * pm, axis=1)[:, m], np.fft.fft(tap * g, axis=1)[:, m]
    Sxx, Spx, Spp = (np.abs(Xk) ** 2).sum(0), (Pk * Xk.conj()).sum(0), (np.abs(Pk) ** 2).sum(0)
    H = Spx / Sxx
    coh2 = np.abs(Spx) ** 2 / (Sxx * Spp)
    sd = np.sqrt((1 - coh2) / (coh2 * K)) * np.abs(H)
    om = 2 * np.pi * f[m] / YEAR
    def res(v):
        s = 2 * np.pi / v[0] * (1 + 0.5j * v[1])
        r = (H - s / (s - om)) / sd
        return np.r_[r.real, r.imag]
    sol = least_squares(res, [432.0, 0.015], x_scale=[1, 0.01])
    return sol.x[0], 1 / sol.x[1]


def r2b(path, y0, y1, comps=COMPS, band=(0.35, 1.36), gain=False, D=5):
    """PM-domain fit, independent implementation: forced response by FFT convolution of the
    daily excitation with the exact one-day impulse response, zero-phase Butterworth band-pass
    (instead of an FFT mask), nuisance fitted jointly, all parameters by scipy least_squares."""
    from scipy.optimize import least_squares
    from scipy.signal import butter, sosfiltfilt
    z = np.load(path)
    mjd = z["mjd"]
    p_all = np.r_[z["p"], z["p_end"]]
    chi_all = sum(z[c] for c in comps)
    a = int(round(51544 + (y0 - 2000) * YEAR)) - mjd[0]
    b = min(int(round(51544 + (y1 - 2000) * YEAR)) - mjd[0], len(mjd))
    chi = chi_all[a:b]                       # daily, day j covers [j, j+1)
    p = p_all[a:b + 1]                       # p at day boundaries j = 0..n
    n = len(chi)
    tj = np.arange(n + 1, dtype=float)
    L = 1 << int(np.ceil(np.log2(2 * n + 2)))
    Fchi = np.fft.fft(np.r_[0j, chi], L)     # chi_j drives the step j -> j+1
    nh = 8
    cols = [np.ones(n + 1), tj / n, (tj / n) ** 2]
    for k in range(1, nh + 1):
        cols += [np.cos(2 * np.pi * k * tj / YEAR), np.sin(2 * np.pi * k * tj / YEAR)]
    N = np.array(cols).T
    fs = 365.25                              # samples per year (daily)
    sos = butter(4, [band[0], band[1]], btype="bandpass", fs=fs, output="sos")
    bp = lambda v: sosfiltfilt(sos, v.real) + 1j * sosfiltfilt(sos, v.imag)
    keep = slice(365 * 2, n + 1 - 365 * 2, D)          # drop filter edge zones, subsample
    def model(v):
        T, iq = v[0], v[1]
        s = 2 * np.pi / T * (1 + 0.5j * iq)
        a1 = np.exp(1j * s)
        h = np.zeros(L, complex)             # p_k gets (1-a1) a1^(k-m) chi_(m-1); input padded by 1
        h[:n + 1] = (1 - a1) * a1 ** np.arange(n + 1)   # truncate: no circular wrap of the slow tail
        forced = np.fft.ifft(np.fft.fft(h) * Fchi)[:n + 1]
        free = a1 ** tj
        return forced, free
    # filtered nuisance columns are fixed; linear parameters are eliminated by lstsq
    # (variable projection), only (T, 1/Q) go to least_squares.
    Nf = np.array([bp(c.astype(complex))[keep] for c in N.T]).T
    pf = bp(p.astype(complex))[keep]
    def lin(v):
        forced, free = model(v)
        cols = [bp(free)[keep]] + ([bp(forced)[keep]] if gain else [])
        A = np.c_[np.array(cols).T, Nf]
        y = pf - (0 if gain else bp(forced)[keep])
        coef = np.linalg.lstsq(A, y, rcond=None)[0]
        return y - A @ coef, coef
    def res(v):
        r = lin(v)[0]
        return np.r_[r.real, r.imag]
    sol = least_squares(res, [432.0, 1 / 60.0], x_scale=[1.0, 0.003], method="trf",
                        ftol=1e-14, xtol=1e-14, gtol=1e-14, max_nfev=500)
    T, iq = sol.x
    al = lin(sol.x)[1][1] if gain else 1.0
    return T, 1 / iq, al


if __name__ == "__main__":
    path = sys.argv[1]
    spans = [(1985, 2010), (1991, 2010), (1993, 2010), (1980, 2026.8), (1990, 2026.8), (2000, 2026.8)]
    if len(sys.argv) > 3:
        spans = [(float(sys.argv[2]), float(sys.argv[3]))]
    for lab, comps in [("AOHS", COMPS), ("AOH", COMPS[:5] + ["HAM_motion"])]:
        for y0, y1 in spans:
            T, Q, _ = r2a(path, y0, y1, comps)
            Tb, Qb, _ = r2b(path, y0, y1, comps)
            Tg, Qg, ag = r2b(path, y0, y1, comps, gain=True)
            Tx, Qx = r2b_xspec(path, y0, y1, comps)
            print(f"{lab:4s} {y0}-{y1}  R2a(N&G replica) T={T:.1f} Q={Q:.0f} | "
                  f"R2b(PM, FFT-conv+Butterworth) T={Tb:.1f} Q={Qb:.1f}; +gain T={Tg:.1f} "
                  f"Q={Qg:.1f} |a|={abs(ag):.3f} arg={np.degrees(np.angle(ag)):.1f} | "
                  f"xspec(neg. control) T={Tx:.1f} Q={Qx:.1f}", flush=True)
