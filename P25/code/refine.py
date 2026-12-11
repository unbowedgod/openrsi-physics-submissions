"""Local refinement of table codes: small random perturbation + SLP, keep the best (MBH, tiny steps)."""
import sys, time; sys.path.insert(0, '.')
import numpy as np
from opt import load_table, unit, maxcos, slp, save, TABLE
n, trials, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)
best = load_table(n); bc = maxcos(best); t0 = time.time()
print(f'N={n} table-code maxcos={bc:.16f}', flush=True)
for k in range(trials):
    sig = rng.choice([1e-5, 1e-4, 3e-4, 1e-3])
    V = unit(best + rng.normal(0, sig, best.shape))
    W, c = slp(V, r=max(sig, 1e-5), rmin=1e-15, maxit=3000)
    flag = ''
    if c < bc:
        best, bc = W, c; flag = ' *'
    print(f'  k={k} sig={sig:.0e} -> {c:.16f}  best={bc:.16f} gain_vs_table={TABLE[n]-bc:+.3e}{flag} t={time.time()-t0:.0f}s', flush=True)
if bc < maxcos(load_table(n)):
    print('saved', save(n, best, bc, f'refine{seed}'))
