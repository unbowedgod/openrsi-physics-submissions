"""Neyman confidence belt for Q (AOHS, 1980-2026.8, Berkson surrogates).

For each true Q on a grid, simulate the pole with the real chi_geo plus a phase-randomised
surrogate of the excitation residual and re-estimate. Two noise spectra:
  nominal      residual at the real best fit (T0, Q0)
  conservative residual at (T0, Q_true): also contains the misfit at Q_true (wider spread)
The CI is the set of Q_true whose sampling distribution of 1/Qhat covers the observed value.

Usage: python -I scripts/neyman.py <daily.npz> <out.json> <nS> <nM> [Q1,Q2,...] [nominal,conservative]
"""
import json, sys, time
import numpy as np
sys.path.insert(0, __file__.replace("\\", "/").rsplit("/", 1)[0])
import cw, sim
from mc import det_split


def main():
    path, out, nS, nM = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    grid = [float(q) for q in sys.argv[5].split(",")] if len(sys.argv) > 5 else \
        [35, 45, 55, 65, 80, 100, 130]
    modes = sys.argv[6].split(",") if len(sys.argv) > 6 else ["nominal", "conservative"]
    comps = cw.COMPS
    d = cw.load(path)
    b = cw.blocks(d, 1980, 2026.8, 10, comps)
    T0, Q0S, _, _ = cw.est_S(b)
    _, Q0M, _ = cw.est_M(b)
    chi = sum(d[c] for c in comps)
    res = dict(T0=T0, obs_S=Q0S, obs_M=Q0M, grid=grid, runs={})
    t0 = time.time()
    for noise in modes:
        for q in grid:
            det, sto = det_split(sim.daily_residual(d, T0, Q0S if noise == "nominal" else q, comps))
            rng = np.random.default_rng(int(q * 1000) + (0 if noise == "nominal" else 7))
            iqS, iqM = [], []
            for i in range(nS):
                s = sim.simulate(d, T0, q, chi + det + sim.surrogate(sto, rng), p0=d["p"][0])
                bs = cw.blocks(s, 1980, 2026.8, 10, comps)
                iqS.append(1 / cw.est_S(bs)[1])
                if i < nM:
                    iqM.append(1 / cw.est_M(bs, start=(T0, 1 / q))[1])
            res["runs"][f"{noise}:{q}"] = dict(iqS=iqS, iqM=iqM)
            print(noise, q, f"{time.time() - t0:.0f}s  S: mean 1/Q {np.mean(iqS):.4f} sd {np.std(iqS):.4f}"
                  f" | M: mean {np.mean(iqM):.4f} sd {np.std(iqM):.4f}", flush=True)
            json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main()
