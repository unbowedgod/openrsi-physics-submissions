"""Core Chandler-wobble estimators (R1).

Liouville (Gross 2015 convention): p + (i/sigma) dp/dt = chi, sigma = 2pi/T (1 + i/2Q).
Key identity: with w = 1/sigma, block-mean geodetic excitation is LINEAR in w:
    chibar_obs = pbar + i w (p(t_{k+1}) - p(t_k)) / Delta          (exact for block means)

Estimator S ("excitation domain", Gross 2005 / Nastula & Gross 2015 style):
    minimise in-band power of chibar_obs(w) - alpha*chibar_geo  -> closed-form complex LS.
Estimator M ("polar-motion domain"):
    p_k = free decay + response of alpha*chi_geo through exact recursion + seasonal nuisance,
    minimise in-band power of the PM residual over (T, 1/Q) by variable projection.
"""
import numpy as np

YEAR = 365.25
COMPS = ["AAM_mass", "AAM_motion", "OAM_mass", "OAM_motion", "HAM_mass", "SLAM_mass"]


def load(path):
    d = np.load(path)
    return {k: d[k] for k in d.files}


def mjd(year):
    return int(round(51544 + (year - 2000.0) * YEAR))


def blocks(d, y0, y1, delta, comps=COMPS):
    """Block means over [t_k, t_k + delta) days. Returns dict with t (block centre, days from
    start), p edges (K+1), pbar (K), chi (K) summed over comps."""
    i0 = mjd(y0) - d["mjd"][0]
    K = (min(mjd(y1) - d["mjd"][0], len(d["mjd"])) - i0) // delta
    n = K * delta
    pd = np.r_[d["p"], d["p_end"]][i0:i0 + n + 1]
    pe = pd[::delta]
    seg = pd[:n + 1]
    # trapezoid mean of p over each block
    pbar = (seg[:-1].reshape(K, delta).sum(1) - 0.5 * pe[:-1] + 0.5 * pe[1:]) / delta
    chid = sum(d[c][i0:i0 + n] for c in comps)
    chi = chid.reshape(K, delta).mean(1)
    t = (np.arange(K) + 0.5) * delta
    return dict(t=t, pe=pe, pbar=pbar, chi=chi, chid=chid, delta=delta, t0=d["mjd"][i0])


def sigma_from_w(w):
    s = 1 / w
    T = 2 * np.pi / s.real
    Q = s.real / (2 * s.imag)
    return T, Q


def seasonal_basis(t, harmonics=range(1, 9), poly=2):
    """Real basis (used with complex coefficients): polynomial + cos/sin of k cpy."""
    tt = (t - t.mean()) / (np.ptp(t) / 2)
    cols = [tt ** j for j in range(poly + 1)]
    for k in harmonics:
        om = 2 * np.pi * k / YEAR
        cols += [np.cos(om * t), np.sin(om * t)]
    return np.array(cols).T


def project_out(B, *ys):
    Qb, _ = np.linalg.qr(B)
    return [y - Qb @ (Qb.T @ y) for y in ys]


def band_mask(K, delta, f1, f2, prograde_only=True):
    f = np.fft.fftfreq(K, d=delta / YEAR)       # cpy
    if prograde_only:
        return (f >= f1) & (f <= f2)
    return (np.abs(f) >= f1) & (np.abs(f) <= f2)


def est_S(b, band=(0.35, 1.36), gain=False, harmonics=range(1, 9), poly=2, taper=False):
    """Closed-form excitation-domain estimator. Returns T, Q, w, alpha."""
    x = 1j * np.diff(b["pe"]) / b["delta"]          # regressor for w
    y = b["pbar"]
    g = b["chi"]
    B = seasonal_basis(b["t"], harmonics, poly)
    x, y, g = project_out(B, x, y, g)
    K = len(y)
    m = band_mask(K, b["delta"], *band)
    win = np.hanning(K) if taper else 1.0
    X, Y, G = (np.fft.fft(v * win)[m] for v in (x, y, g))
    if gain:          # minimise |Y + w X - alpha G|^2
        A = np.c_[X, -G]
        sol = np.linalg.lstsq(A, -Y, rcond=None)[0]
        w, alpha = sol[0], sol[1]
    else:
        w = -np.vdot(X, Y - G) / np.vdot(X, X)
        alpha = 1.0
    T, Q = sigma_from_w(w)
    return T, Q, w, alpha


def forced(chid, sigma, delta):
    """Exact daily recursion p_{j+1} = a1 p_j + (1-a1) chi_j from p_0 = 0 (chi const per day),
    sampled at block edges."""
    from scipy.signal import lfilter
    a1 = np.exp(1j * sigma)
    y = lfilter([1.0], [1.0, -a1], (1 - a1) * chid)
    return np.r_[0j, y][::delta]


class PMFit:
    """Polar-motion-domain estimator: in-band power of p - free - alpha*forced(chi_geo)
    after projecting out polynomial + seasonal nuisance (variable projection)."""

    def __init__(self, b, band=(0.35, 1.36), gain=False, harmonics=range(1, 9), poly=2):
        self.b, self.gain = b, gain
        self.te = np.r_[0.0, (np.arange(len(b["chi"])) + 1) * b["delta"]]
        self.Qb = np.linalg.qr(seasonal_basis(self.te, harmonics, poly))[0]
        self.m = band_mask(len(self.te), b["delta"], *band)

    def _proj(self, v):
        return np.fft.fft(v - self.Qb @ (self.Qb.T @ v))[self.m]

    def cost(self, T, Q):
        sigma = 2 * np.pi / T * (1 + 0.5j / Q)
        zf = forced(self.b["chid"], sigma, self.b["delta"])
        free = np.exp(1j * sigma * self.te)
        target = self.b["pe"] - (0 if self.gain else zf)
        cols = [free] + ([zf] if self.gain else [])
        A = np.array([self._proj(c) for c in cols]).T
        y = self._proj(target)
        coef = np.linalg.lstsq(A, y, rcond=None)[0]
        r = y - A @ coef
        return np.vdot(r, r).real, coef

    def fit(self, start=None):
        from scipy.optimize import minimize
        f = lambda v: self.cost(v[0], 1 / max(v[1], 1e-6))[0]
        if start is None:
            best = min((f((T, iq)), T, iq) for T in np.arange(420, 446, 1.0)
                       for iq in np.arange(0.0005, 0.06, 0.0025))
            start = best[1:]
        r = minimize(f, list(start), method="Nelder-Mead",
                     options=dict(xatol=1e-5, fatol=1e-12, maxiter=600))
        T, iq = r.x
        _, coef = self.cost(T, 1 / iq)
        return T, 1 / iq, (coef[1] if self.gain else 1.0)


def est_M(b, band=(0.35, 1.36), gain=False, start=None):
    return PMFit(b, band, gain).fit(start)
