"""Build a daily dataset from raw IERS EOP 20 C04 + ESMGFZ EAM files.

Usage: python -I scripts/load.py <rawdir> <out.npz>
Conventions (Gross 2015 / Barnes et al. 1983):
  p   = x - i*y          (pole, mas) sampled at 0h UTC of each MJD
  chi = chi1 + i*chi2    (excitation, mas) = mean over [MJD, MJD+1)
  Liouville: p + (i/sigma_c) dp/dt = chi,  sigma_c = 2*pi/T*(1 + i/(2Q))
"""
import glob, os, re, sys
import numpy as np

MAS = 180 / np.pi * 3600e3          # radians -> mas
ROW = re.compile(r"^\s*\d{4}\s+\d")


def rows(path):
    with open(path, encoding="latin-1") as f:
        return [l.split() for l in f if ROW.match(l)]


def load_c04(path):
    a = np.array([r[:7] for r in rows(path)], float)
    mjd = a[:, 4].round().astype(int)
    p = (a[:, 5] - 1j * a[:, 6]) * 1e3            # arcsec -> mas, p = x - i y
    return mjd, p


def load_eam(files, ncol):
    a = np.array([r[:5 + ncol] for f in files for r in rows(f)], float)
    a = a[np.argsort(a[:, 4], kind="stable")]
    _, keep = np.unique(a[:, 4], return_index=True)   # drop duplicate epochs at year ends
    return a[keep, 4], a[keep, 5:] * MAS


def daily_mean_3h(t, v, days):
    """Trapezoid mean over [d, d+1) from 3-hourly samples (00..24h)."""
    idx = np.round((t - days[0]) * 8).astype(int)
    n = (days[-1] - days[0] + 1) * 8 + 1
    g = np.full((n, v.shape[1]), np.nan)
    ok = (idx >= 0) & (idx < n)
    g[idx[ok]] = v[ok]
    w = np.r_[0.5, np.ones(7), 0.5] / 8
    out = np.array([w @ g[8 * k:8 * k + 9] for k in range(len(days))])
    return out


def daily_mean_24h(t, v, days):
    """Daily files are already daily means stamped at 12h."""
    out = np.full((len(days), v.shape[1]), np.nan)
    k = np.floor(t).astype(int) - days[0]
    ok = (k >= 0) & (k < len(days))
    out[k[ok]] = v[ok]
    return out


def latest_version(files):
    by_year = {}
    for f in sorted(files):
        y = f[-8:-4]
        by_year[y] = f          # sorted => v1.2 overrides v1.1
    return [by_year[y] for y in sorted(by_year)]


def main(raw, out):
    mjd_p, p = load_c04(os.path.join(raw, "eop", "eopc04.1962-now"))
    comps = {}
    for name, ncol, step in [("AAM", 6, 3), ("OAM", 6, 3), ("HAM", 6, 24), ("SLAM", 3, 24)]:
        files = latest_version(glob.glob(os.path.join(raw, "esmgfz", name, f"ESMGFZ_{name}_v*.asc")))
        t, v = load_eam(files, ncol)
        comps[name] = (t, v, step)
    d0 = int(max(np.ceil(comps[c][0][0]) for c in comps))
    d1 = int(min(np.floor(comps[c][0][-1]) for c in comps)) - 1
    d1 = min(d1, mjd_p[-1] - 1)
    days = np.arange(d0, d1 + 1)
    res = {"mjd": days}
    pi = dict(zip(mjd_p, p))
    res["p"] = np.array([pi[d] for d in days])            # at 0h of each day
    res["p_end"] = pi[days[-1] + 1]                       # closing epoch
    for name, (t, v, step) in comps.items():
        dm = (daily_mean_3h if step == 3 else daily_mean_24h)(t, v, days)
        res[name + "_mass"] = dm[:, 0] + 1j * dm[:, 1]
        if v.shape[1] == 6:
            res[name + "_motion"] = dm[:, 3] + 1j * dm[:, 4]
    bad = {k: int(np.isnan(v).sum()) for k, v in res.items() if np.iscomplexobj(v)}
    print("days", days[0], days[-1], len(days), "NaNs", bad)
    np.savez(out, **res)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
