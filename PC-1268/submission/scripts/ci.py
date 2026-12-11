"""Neyman CI for Q from one or more neyman.py outputs.

Runs with equal seeds are nested (same surrogate stream), so per key the longest list is kept.
For each noise mode and estimator: per grid point the empirical tail probabilities of the observed
1/Q, then a belt with mean and sd of 1/Qhat interpolated linearly in 1/Q_true, inverted on a fine grid
(central 68% and 95%, Gaussian at each Q_true).

Usage: python -I scripts/ci.py <neyman.json> [more.json ...]
"""
import json, sys
import numpy as np

runs, obs = {}, None
for f in sys.argv[1:]:
    r = json.load(open(f))
    obs = dict(S=1 / r["obs_S"], M=1 / r["obs_M"])
    for k, v in r["runs"].items():
        mode, q = k.split(":")
        old = runs.setdefault(f"{mode}:{float(q)}", dict(iqS=[], iqM=[]))
        for e in ("iqS", "iqM"):
            if len(v[e]) > len(old[e]):
                old[e] = v[e]

print(f"observed 1/Q: S {obs['S']:.5f} (Q {1/obs['S']:.1f})  M {obs['M']:.5f} (Q {1/obs['M']:.1f})")
for mode in ("nominal", "conservative"):
    keys = sorted((float(k.split(":")[1]), k) for k in runs if k.startswith(mode + ":"))
    if not keys:
        continue
    for est in ("S", "M"):
        print(f"\n== {mode} {est}")
        print("  Q_true   n   mean1/Q   sd      P(1/Qhat>=obs)  P(1/Qhat<=obs)")
        iq, mu, sd, phi, plo = [], [], [], [], []
        for q, k in keys:
            x = np.array(runs[k]["iq" + est])
            hi, lo = np.mean(x >= obs[est]), np.mean(x <= obs[est])
            print(f"  {q:6.0f} {len(x):4d}  {x.mean():.5f}  {x.std(ddof=1):.5f}   {hi:.3f}           {lo:.3f}")
            iq.append(1 / q); mu.append(x.mean()); sd.append(x.std(ddof=1))
            phi.append(hi); plo.append(lo)
        o = np.argsort(iq); iq, mu, sd = np.array(iq)[o], np.array(mu)[o], np.array(sd)[o]
        phi, plo = np.array(phi)[o], np.array(plo)[o]
        # monotone envelopes (belts can saturate at low Q); this only widens the interval
        phi = np.maximum.accumulate(phi); plo = np.maximum.accumulate(plo[::-1])[::-1]
        # empirical central interval: upper Q limit where P(>=obs) = a/2, lower where P(<=obs) = a/2
        for a, lab in ((0.32, "68%"), (0.05, "95%")):
            up = ">=%.0f" % (1 / iq[0]) if phi[0] > a / 2 else "%.0f" % (1 / np.interp(a / 2, phi, iq))
            lw = "<=%.0f" % (1 / iq[-1]) if plo[-1] > a / 2 else "%.0f" % (1 / np.interp(a / 2, plo[::-1], iq[::-1]))
            print(f"  {lab} empirical-tail CI: Q in [{lw}, {up}]")
        fine = np.linspace(iq[0], iq[-1], 4001)
        m, s = np.interp(fine, iq, mu), np.interp(fine, iq, sd)
        for z, lab in ((1.0, "68%"), (1.96, "95%")):
            inside = np.abs(obs[est] - m) <= z * s
            if not inside.any():
                print(f"  {lab}: empty on grid"); continue
            qs = 1 / fine[inside]
            lo_open = inside[-1]   # touches the lowest grid Q
            hi_open = inside[0]    # touches the highest grid Q
            print(f"  {lab} CI: Q in [{'<=' if lo_open else ''}{qs.min():.0f}, "
                  f"{'>=' if hi_open else ''}{qs.max():.0f}]")
