"""Surrogate Monte Carlo: sampling distribution and bias of the S/M estimators under
three error scenarios built from the real excitation residual.

  A "berkson" (missing excitation):  chi_true = chi_geo + det + r*      model = chi_geo
  B "classical" (spurious model noise): chi_true = chi_geo + det         model = chi_geo + r*
  C "gain" (model amplitude off):    chi_true = chi_geo + det + r*      model = g * chi_geo
r* = phase-randomised surrogate of the real daily residual chi_obs(T,Q) - chi_geo after
removing poly2 + 1..8 cpy harmonics (det). Truth (T,Q) = the real-data S estimate.

Usage: python -I scripts/mc.py <daily.npz> <out.json> <scenario> <nsim> [nsim_M] [g] [y0] [y1] [comps|-] [Q_true]
"""
import json, sys, time
import numpy as np
sys.path.insert(0, __file__.replace("\\", "/").rsplit("/", 1)[0])
import cw, sim


def det_split(r):
    t = np.arange(len(r), dtype=float)
    B = cw.seasonal_basis(t + 0.5)
    Qb = np.linalg.qr(B)[0]
    det = Qb @ (Qb.T @ r)
    return det, r - det


def main():
    path, out, scen, nsim = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    nsim_m = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    g = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
    y0 = float(sys.argv[7]) if len(sys.argv) > 7 else 1980.0
    y1 = float(sys.argv[8]) if len(sys.argv) > 8 else 2026.8
    comps = sys.argv[9].split(",") if len(sys.argv) > 9 and sys.argv[9] != "-" else cw.COMPS
    q_override = float(sys.argv[10]) if len(sys.argv) > 10 else None
    d = cw.load(path)
    b = cw.blocks(d, y0, y1, 10, comps)
    T0, Q0, _, _ = cw.est_S(b)
    chi = sum(d[c] for c in comps)
    if q_override:   # Neyman test of H0: Q = q_override. Conservative: the noise spectrum is the
        Q0 = q_override  # residual chi_obs(T0, Q_H0) - chi_geo, which also contains the misfit at Q_H0.
    det, sto = det_split(sim.daily_residual(d, T0, Q0, comps))
    rng = np.random.default_rng(12345)
    rows = []
    t_start = time.time()
    for i in range(nsim):
        rs = sim.surrogate(sto, rng)
        if scen == "berkson":
            chi_true, model = chi + det + rs, chi
        elif scen == "classical":
            chi_true, model = chi + det, chi + rs
        elif scen == "gain":
            chi_true, model = chi + det + rs, g * chi
        else:
            raise SystemExit("bad scenario")
        s = sim.simulate(d, T0, Q0, chi_true, p0=d["p"][0])
        s["MODEL"] = model
        bs = cw.blocks(s, y0, y1, 10, ["MODEL"])
        r = dict(i=i)
        r["S"] = cw.est_S(bs)[:2]
        T, Q, w, a = cw.est_S(bs, gain=True)
        r["Sg"] = (T, Q, abs(a), float(np.angle(a)))
        if i < nsim_m:
            r["M"] = cw.est_M(bs, start=(T0, 1 / Q0))[:2]
            T, Q, a = cw.est_M(bs, gain=True, start=(T0, 1 / Q0))
            r["Mg"] = (T, Q, abs(a), float(np.angle(a)))
        rows.append({k: (list(map(float, v)) if isinstance(v, tuple) else v) for k, v in r.items()})
        if i % 50 == 0:
            print(i, f"{time.time() - t_start:.0f}s", rows[-1], flush=True)
    json.dump(dict(truth=[T0, Q0], scenario=scen, g=g, span=[y0, y1], comps=comps, rows=rows),
              open(out, "w"))


if __name__ == "__main__":
    main()
