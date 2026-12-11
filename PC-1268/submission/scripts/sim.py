"""Synthetic tests and surrogate uncertainty for the Chandler estimators.

simulate(): build a synthetic daily dataset whose pole p obeys the Liouville equation exactly
(daily piecewise-constant excitation) with chosen T, Q and excitation chi_true.
"""
import sys
import numpy as np
sys.path.insert(0, __file__.rsplit("\\", 1)[0].rsplit("/", 1)[0])
import cw


def simulate(d, T, Q, chi_true, p0=0j, extra_p=None):
    sig = 2 * np.pi / T * (1 + 0.5j / Q)
    a = np.exp(1j * sig)
    c = (1 - a) * chi_true
    p = np.empty(len(chi_true) + 1, complex)
    p[0] = p0
    for k in range(len(chi_true)):
        p[k + 1] = a * p[k] + c[k]
    if extra_p is not None:
        p = p + extra_p
    out = dict(d)
    out["p"], out["p_end"] = p[:-1], p[-1]
    return out


def surrogate(r, rng):
    """Phase-randomised complex surrogate with the same periodogram as r."""
    R = np.fft.fft(r)
    ph = np.exp(2j * np.pi * rng.random(len(r)))
    return np.fft.ifft(np.abs(R) * ph)


def daily_residual(d, T, Q, comps):
    """Daily excitation residual chi_obs(T,Q) - chi_geo (exact daily identity)."""
    w = 1 / (2 * np.pi / T * (1 + 0.5j / Q))
    pe = np.r_[d["p"], d["p_end"]]
    pbar = 0.5 * (pe[:-1] + pe[1:])
    chi_obs = pbar + 1j * w * np.diff(pe)
    return chi_obs - sum(d[c] for c in comps)


def selftest():
    d = cw.load("data/proc/daily.npz")
    comps = cw.COMPS
    chi = sum(d[c] for c in comps)
    t = np.arange(len(chi))
    seas = 30 * np.exp(2j * np.pi * t / 365.25) + 5 * np.exp(-2j * np.pi * t / 365.25)
    # noise-free: estimators must return the truth
    for T, Q in [(432.0, 80.0), (430.4, 130.0), (434.0, 40.0)]:
        s = simulate(d, T, Q, chi + seas, p0=100 + 50j)
        b = cw.blocks(s, 1980, 2026.8, 10, comps)
        # model chi_geo excludes the seasonal term -> nuisance must absorb it
        Ts, Qs, _, _ = cw.est_S(b)
        Tm, Qm, _ = cw.est_M(b)
        print(f"truth T={T} Q={Q}:  S T={Ts:.3f} Q={Qs:.2f} | M T={Tm:.3f} Q={Qm:.2f}")
        assert abs(Ts - T) < 0.05 and abs(Qs / Q - 1) < 0.01, "S failed"
        assert abs(Tm - T) < 0.05 and abs(Qm / Q - 1) < 0.01, "M failed"
    print("selftest OK")


if __name__ == "__main__":
    selftest()
