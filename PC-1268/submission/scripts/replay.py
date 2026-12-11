"""R3 clean replay: raw downloads -> daily dataset -> self-tests -> all point estimates.

Usage: python -I scripts/replay.py <rawdir> <workdir>
Prints a report (redirect to check_output.txt). Exit code 1 if any check fails.
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import load, cw, sim, r2

AOHS = cw.COMPS
AOH = ["AAM_mass", "AAM_motion", "OAM_mass", "OAM_motion", "HAM_mass", "HAM_motion"]
AO = ["AAM_mass", "AAM_motion", "OAM_mass", "OAM_motion"]
FAIL = []


def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


def main(raw, work):
    os.makedirs(work, exist_ok=True)
    npz = os.path.join(work, "daily.npz")
    load.main(raw, npz)
    d = cw.load(npz)
    print(f"dataset MJD {d['mjd'][0]}..{d['mjd'][-1]} ({len(d['mjd'])} days)")

    print("\n== self-tests on noise-free synthetic data (real chi_geo + seasonal term)")
    chi = sum(d[c] for c in AOHS)
    t = np.arange(len(chi))
    seas = 30 * np.exp(2j * np.pi * t / 365.25) + 5 * np.exp(-2j * np.pi * t / 365.25)
    for T, Q in [(432.0, 80.0), (430.4, 130.0), (434.0, 40.0)]:
        s = sim.simulate(d, T, Q, chi + seas, p0=100 + 50j)
        b = cw.blocks(s, 1980, 2026.8, 10, AOHS)
        Ts, Qs, _, _ = cw.est_S(b)
        Tm, Qm, _ = cw.est_M(b)
        tmp = os.path.join(work, "synth.npz")
        np.savez(tmp, **s)
        Tb, Qb, _ = r2.r2b(tmp, 1980, 2026.8, AOHS)
        Ta, Qa, _ = r2.r2a(tmp, 1980, 2026.8, AOHS)
        os.remove(tmp)
        print(f"truth ({T},{Q}): S ({Ts:.3f},{Qs:.2f})  M ({Tm:.3f},{Qm:.2f})  R2b ({Tb:.3f},{Qb:.2f})"
              f"  R2a/N&G-replica ({Ta:.1f},{Qa:.0f})")
        for lab, TT, QQ in [("S", Ts, Qs), ("M", Tm, Qm), ("R2b", Tb, Qb)]:
            check(abs(TT - T) < 0.05 and abs(QQ / Q - 1) < 0.01, f"{lab} recovers ({T},{Q})")

    print("\n== real data: T [days], Q; gain = |alpha| (free complex gain on chi_geo)")
    rows = {}
    for lab, comps in [("AOHS", AOHS), ("AOH", AOH), ("AO", AO)]:
        for y0, y1 in [(1980, 2026.8), (1980, 2003.4), (2003.4, 2026.8), (1980, 2010), (1985, 2010)]:
            b = cw.blocks(d, y0, y1, 10, comps)
            S = cw.est_S(b); Sg = cw.est_S(b, gain=True)
            M = cw.est_M(b); Mg = cw.est_M(b, gain=True)
            Ta, Qa, _ = r2.r2a(npz, y0, y1, comps)
            Tb, Qb, _ = r2.r2b(npz, y0, y1, comps)
            rows[(lab, y0, y1)] = dict(S=S[:2], M=M[:2], R2a=(Ta, Qa), R2b=(Tb, Qb))
            print(f"{lab:4s} {y0}-{y1}: S {S[0]:.1f}/{S[1]:.1f}  S+g {Sg[0]:.1f}/{Sg[1]:.1f}/{abs(Sg[3]):.2f}"
                  f"  M {M[0]:.1f}/{M[1]:.1f}  M+g {Mg[0]:.1f}/{Mg[1]:.1f}/{abs(Mg[2]):.2f}"
                  f"  R2a {Ta:.1f}/{Qa:.0f}  R2b {Tb:.1f}/{Qb:.1f}", flush=True)

    print("\n== cross-checks between independent implementations (full span)")
    for lab in ("AOHS", "AOH"):
        r = rows[(lab, 1980, 2026.8)]
        check(abs(1 / r["S"][1] - 1 / r["R2a"][1]) < 0.003, f"{lab}: S vs R2a (N&G replica) 1/Q within 0.003")
        check(abs(1 / r["M"][1] - 1 / r["R2b"][1]) < 0.002, f"{lab}: M vs R2b 1/Q within 0.002")
        check(abs(r["M"][0] - r["R2b"][0]) < 0.5, f"{lab}: M vs R2b T within 0.5 d")
    base = rows[("AOHS", 1980, 2026.8)]
    print(f"\nHEADLINE POINT ESTIMATE (M, AOHS, 1980-2026.8): T = {base['M'][0]:.2f} d, Q = {base['M'][1]:.1f}")
    print(f"\n{len(FAIL)} checks failed" if FAIL else "\nALL CHECKS PASSED")
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
