"""S-estimator with separate free complex gains for mass and motion terms (closed form)."""
import sys; sys.path.insert(0, __file__.replace("\\", "/").rsplit("/", 1)[0])
import numpy as np, cw
d = cw.load(sys.argv[1] if len(sys.argv) > 1 else "data/proc/daily.npz")
MASS = ["AAM_mass", "OAM_mass", "HAM_mass", "SLAM_mass"]; MOT = ["AAM_motion", "OAM_motion"]
for y0, y1 in [(1980, 2026.8), (1990, 2026.8), (1980, 2003.4), (2003.4, 2026.8)]:
    bm = cw.blocks(d, y0, y1, 10, MASS); bo = cw.blocks(d, y0, y1, 10, MOT)
    x = 1j * np.diff(bm["pe"]) / 10; y = bm["pbar"]; gm = bm["chi"]; go = bo["chi"]
    x, y, gm, go = cw.project_out(cw.seasonal_basis(bm["t"]), x, y, gm, go)
    m = cw.band_mask(len(y), 10, 0.35, 1.36)
    X, Y, Gm, Go = (np.fft.fft(v)[m] for v in (x, y, gm, go))
    sol = np.linalg.lstsq(np.c_[X, -Gm, -Go], -Y, rcond=None)[0]
    T, Q = cw.sigma_from_w(sol[0])
    print(f"{y0}-{y1}: T={T:.1f} Q={Q:.1f} mass gain={abs(sol[1]):.3f}@{np.degrees(np.angle(sol[1])):.1f}deg "
          f"motion gain={abs(sol[2]):.3f}@{np.degrees(np.angle(sol[2])):.1f}deg")
