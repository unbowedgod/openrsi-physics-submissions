"""Sensitivity sweep of T, Q for the S (excitation-domain) and M (PM-domain) estimators,
with fixed (alpha=1) and free complex gain. Writes a markdown table.

Usage: python -I scripts/sens.py <daily.npz> <out.md>
"""
import sys
import numpy as np
sys.path.insert(0, __file__.replace("\\", "/").rsplit("/", 1)[0])
import cw

AOHS = cw.COMPS
AOH = ["AAM_mass", "AAM_motion", "OAM_mass", "OAM_motion", "HAM_mass", "HAM_motion"]
ALL = AOH + ["SLAM_mass"]
AO = ["AAM_mass", "AAM_motion", "OAM_mass", "OAM_motion"]
MASS = ["AAM_mass", "OAM_mass", "HAM_mass", "SLAM_mass"]
BASE = dict(comps=AOHS, y0=1980.0, y1=2026.8, band=(0.35, 1.36), harm=range(1, 9), poly=2,
            delta=10, scale_mass=1.0, scale_motion=1.0)

CONFIGS = [
    ("base: AOHS 1980-2026.8, band 0.35-1.36, harm 1-8, poly2, D=10", {}),
    ("comps AOH (no SLAM)", dict(comps=AOH)),
    ("comps AOH+SLAM (all incl. HAM motion)", dict(comps=ALL)),
    ("comps AO only (no hydrology/SLAM)", dict(comps=AO)),
    ("comps mass terms only", dict(comps=MASS)),
    ("span 1980-2003.4", dict(y1=2003.4)),
    ("span 2003.4-2026.8", dict(y0=2003.4)),
    ("span 1990-2026.8", dict(y0=1990.0)),
    ("span 1994-2026.8 (GNSS era)", dict(y0=1994.0)),
    ("span 1980-2010 (pre-collapse)", dict(y1=2010.0)),
    ("span 1985-2010 (Nastula&Gross span)", dict(y0=1985.0, y1=2010.0)),
    ("band 0.75-0.96", dict(band=(0.75, 0.96))),
    ("band 0.55-1.16", dict(band=(0.55, 1.16))),
    ("band 0.25-1.46", dict(band=(0.25, 1.46))),
    ("band 0.05-1.66", dict(band=(0.05, 1.66))),
    ("harmonics 1-2 cpy only", dict(harm=range(1, 3))),
    ("poly degree 1", dict(poly=1)),
    ("poly degree 4", dict(poly=4)),
    ("D=5 d blocks", dict(delta=5)),
    ("all chi_geo x0.9", dict(scale_mass=0.9, scale_motion=0.9)),
    ("all chi_geo x1.1", dict(scale_mass=1.1, scale_motion=1.1)),
    ("motion x1.12, mass x1.03 (TF change of the size discussed by Chen et al. 2023)",
     dict(scale_mass=1.03, scale_motion=1.12)),
]


def run(d, c):
    dd = dict(d)
    dd["X"] = sum(d[k] * (c["scale_motion"] if "motion" in k else c["scale_mass"]) for k in c["comps"])
    b = cw.blocks(dd, c["y0"], c["y1"], c["delta"], ["X"])
    kw = dict(band=c["band"], harmonics=c["harm"], poly=c["poly"])
    S = cw.est_S(b, **kw)
    Sg = cw.est_S(b, gain=True, **kw)
    M = cw.PMFit(b, c["band"], False, c["harm"], c["poly"]).fit()
    Mg = cw.PMFit(b, c["band"], True, c["harm"], c["poly"]).fit()
    return S, Sg, M, Mg


def main(path, out):
    d = cw.load(path)
    lines = ["| configuration | S: T, Q | S+gain: T, Q, abs(alpha) | M: T, Q | M+gain: T, Q, abs(alpha) |",
             "|---|---|---|---|---|"]
    for name, over in CONFIGS:
        c = dict(BASE, **over)
        S, Sg, M, Mg = run(d, c)
        line = (f"| {name} | {S[0]:.1f}, {S[1]:.0f} | {Sg[0]:.1f}, {Sg[1]:.0f}, {abs(Sg[3]):.2f} | "
                f"{M[0]:.1f}, {M[1]:.0f} | {Mg[0]:.1f}, {Mg[1]:.0f}, {abs(Mg[2]):.2f} |")
        print(line, flush=True)
        lines.append(line)
    open(out, "w", encoding="utf-8").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
