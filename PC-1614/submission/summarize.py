"""Summarise the multistart runs: cluster final energies (excess over BCC) and count how often each level is reached."""
import json, glob
import numpy as np
res = []
for f in sorted(glob.glob('ms_*.json')):
    d = json.load(open(f)); res += d['results']
dE = np.array(sorted(r['dE'] for r in res))
print(f"{len(dE)} local minimisations; min excess over BCC = {dE.min():.3e}; "
      f"number with excess < 1e-12: {(dE < 1e-12).sum()}; with excess < 0 beyond float noise (-1e-12): {(dE < -1e-12).sum()}")
levels = []
for v in dE:
    if levels and abs(v - levels[-1][0]) <= max(1e-9, 1e-6 * abs(v)):
        levels[-1][1] += 1
    else:
        levels.append([v, 1])
print("lowest distinct levels (excess, count):")
for v, c in levels[:12]:
    print(f"  {v: .6e}  x{c}")
