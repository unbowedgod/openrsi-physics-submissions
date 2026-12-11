"""Split-sample consistency: are the 1980-2003.4 and 2003.4-2026.8 estimates of 1/Q consistent
with the surrogate-predicted sampling spread? Berkson surrogates, nominal noise (residual at
the full-span best fit), truth = full-span S estimate.

Usage: python -I scripts/halves.py <daily.npz> <out.json> <nS> <nM>
"""
import json, sys
import numpy as np
sys.path.insert(0, __file__.replace("\\", "/").rsplit("/", 1)[0])
import cw, sim
from mc import det_split

SPANS = [(1980.0, 2003.4), (2003.4, 2026.8), (1980.0, 2010.0), (2010.0, 2026.8)]


def main():
    path, out, nS, nM = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    comps = cw.COMPS
    d = cw.load(path)
    T0, Q0, _, _ = cw.est_S(cw.blocks(d, 1980, 2026.8, 10, comps))
    chi = sum(d[c] for c in comps)
    det, sto = det_split(sim.daily_residual(d, T0, Q0, comps))
    obs = {}
    for y0, y1 in SPANS:
        b = cw.blocks(d, y0, y1, 10, comps)
        obs[f"{y0}-{y1}"] = dict(S=1 / cw.est_S(b)[1], M=1 / cw.est_M(b)[1])
    rng = np.random.default_rng(2026)
    sims = {k: dict(S=[], M=[]) for k in obs}
    for i in range(nS):
        s = sim.simulate(d, T0, Q0, chi + det + sim.surrogate(sto, rng), p0=d["p"][0])
        for y0, y1 in SPANS:
            k = f"{y0}-{y1}"
            b = cw.blocks(s, y0, y1, 10, comps)
            sims[k]["S"].append(1 / cw.est_S(b)[1])
            if i < nM:
                sims[k]["M"].append(1 / cw.est_M(b, start=(T0, 1 / Q0))[1])
    rep = dict(truth=[T0, Q0], obs=obs, sims=sims, tests={})
    for est in ("S", "M"):
        for a, bb in [(SPANS[0], SPANS[1]), (SPANS[2], SPANS[3])]:
            ka, kb = f"{a[0]}-{a[1]}", f"{bb[0]}-{bb[1]}"
            da = np.array(sims[ka][est]); db = np.array(sims[kb][est])
            n = min(len(da), len(db))
            diff_sd = np.std(da[:n] - db[:n])           # same surrogate realisation -> paired
            dobs = obs[ka][est] - obs[kb][est]
            frac = np.mean(np.abs((da[:n] - db[:n]) - np.mean(da[:n] - db[:n])) >= abs(dobs))
            rep["tests"][f"{est}:{ka} vs {kb}"] = dict(diff_obs=dobs, diff_sd=diff_sd,
                                                       z=dobs / diff_sd, frac_as_extreme=frac)
            print(est, ka, "vs", kb, f"obs 1/Q {obs[ka][est]:.4f} vs {obs[kb][est]:.4f}  "
                  f"diff {dobs:+.4f}  sim sd {diff_sd:.4f}  z={dobs / diff_sd:+.2f}  "
                  f"P(|diff|>=obs)={frac:.3f}", flush=True)
    json.dump(rep, open(out, "w"))


if __name__ == "__main__":
    main()
