"""Start vectors (no proof burden) for redteam2.py at ITS field H' (it uses a tighter tail-sum bound than cert2.py, so
H' < H by ~3e-8 and cert2's trial vectors are ~7e-8 off in Collatz width).
usage: python rt_trial.py spec.json [spec_trialIDX.npy] -> spec_rt_trial{0,1}.npy   (env ONLY=0|1: one field)
With cert2's two trial vectors (fields H, H+s0) the warm start is their linear interpolation to H' (and H'+s0),
followed by Krylov-Schur and power polish at the red team's field."""
import os, sys, json, math
os.environ.setdefault('NUMBA_NUM_THREADS', '6'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '6')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from decimal import Decimal, getcontext
import numpy as np
from fastprobe import Model
from ks import perron_ks
getcontext().prec = 70
spec = json.load(open(sys.argv[1])); R = int(spec['R']); BETA = F(spec['beta']); U = F(spec['u']); S0 = F(spec['s0'])
dy = lambda x: F((F(x).numerator << 100) // F(x).denominator, 1 << 100)
tails = [(dy((-Decimal(t['c'])).exp()), dy(Decimal(t['a'])), int(t['P'])) for t in spec['tails']]
Q = 3000
tail_up = sum((F(1, r * r) for r in range(R + 1, Q + 1)), F(0)) + F(2, 2 * Q + 1)
H = 2 * BETA * U * (tail_up - sum((a / (1 - q) for q, a, P in tails), F(0)))
MZ = 4096; Z = 1 << 90   # cert2.py's tail bound, only to place H' between cert2's two fields
zeta_up = F(sum((Z + r * r - 1) // (r * r) for r in range(1, MZ + 1)), Z) + F(1, MZ)
Hc = 2 * BETA * U * (zeta_up - sum((F(1, r * r) for r in range(1, R + 1)), F(0)) - sum((a / (1 - q) for q, a, P in tails), F(0)))
t = float((H - Hc) / S0)
ONLY = os.environ.get('ONLY', '')   # '0' or '1': redo one field only (e.g. after a memory failure)
warm = None
if len(sys.argv) > 2 and all(os.path.exists(sys.argv[2].replace('IDX', str(i))) for i in (0, 1)):
    c0 = np.load(sys.argv[2].replace('IDX', '0')).ravel(); c1 = np.load(sys.argv[2].replace('IDX', '1')).ravel()
    warm = [np.maximum(c0 + t * (c1 - c0), 1e-300) if ONLY != '1' else None,
            np.maximum(c1 + t * (c1 - c0), 1e-300) if ONLY != '0' else None]; del c0, c1
M = Model(R, float(BETA), [(float(q), float(a), P) for q, a, P in tails]); v = None
NCV = int(os.environ.get('NCV', '12'))
for idx, h in enumerate((H, H + S0)):
    if ONLY and str(idx) != ONLY: continue
    if warm is not None:
        v = warm[idx]
    mv = M.op(float(h)); lam, v, nmv = perron_ks(mv, M.N * M.T, v, tol=float(os.environ.get('KSTOL', '1e-11')), m=NCV, p=min(5, max(2, NCV // 2)))
    v = np.maximum(v, 1e-300)
    for it in range(3000):
        o = mv(v); r = o / v; lo, hi = float(r.min()), float(r.max())
        if hi - lo < float(os.environ.get('WIDTH', '1e-10')): break  # redteam2 stops at 3e-10
        v = o / o.max(); v = np.maximum(v, 1e-300)
    np.save(sys.argv[1].replace('.json', '') + f'_rt_trial{idx}.npy', v.reshape((M.N,) + tuple(M.dims)))
    print(json.dumps(dict(field=idx, interp_t=t, ks=nmv, polish=it, width=hi - lo)), flush=True)
