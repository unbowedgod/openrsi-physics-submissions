import json, sys
import numpy as np
for f in sys.argv[1:]:
    r = json.load(open(f))
    T0, Q0 = r["truth"]
    print(f"== {f}: scenario={r['scenario']} g={r['g']} truth T={T0:.2f} Q={Q0:.1f} span={r['span']}")
    for key in ("S", "Sg", "M", "Mg"):
        v = np.array([row[key] for row in r["rows"] if key in row])
        if not len(v): continue
        T, Q = v[:, 0], v[:, 1]
        iq = 1 / Q
        pct = lambda x, q: np.percentile(x, q)
        s = (f"  {key:2s} n={len(v):3d} T: mean={T.mean():.2f} sd={T.std():.2f} | 1/Q: mean={iq.mean():.4f} "
             f"sd={iq.std():.4f} (truth {1/Q0:.4f}) | Q median={np.median(Q):.1f} 16-84%=({1/pct(iq,84):.1f},{1/pct(iq,16):.1f}) "
             f"2.5-97.5%=({1/pct(iq,97.5):.1f},{1/pct(iq,2.5):.1f}) frac(1/Q<0)={np.mean(iq<0):.3f}")
        if v.shape[1] > 2:
            s += f" | |alpha| mean={v[:,2].mean():.3f} sd={v[:,2].std():.3f} arg mean={np.degrees(v[:,3]).mean():.1f}"
        print(s)
