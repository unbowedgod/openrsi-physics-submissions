"""R2 audit, step A: rerun chosen chunks with the production tests and keep a random sample of leaves
(box as popped, before contraction, together with the production verdict).
usage: python audit_sample.py RUNDIR OUT.npz nchunks rate seed
"""
import sys, numpy as np, numba as nb
import bb5
from bb5 import contract, exclude, inside, NV

@nb.njit(cache=True)
def run_sample(lo0, hi0, K, minw, maxboxes, rate, seed, cap):
    np.random.seed(seed)
    stack_lo = np.empty((4000, NV)); stack_hi = np.empty((4000, NV))
    stack_lo[0] = lo0; stack_hi[0] = hi0; sp = 1
    S = np.zeros((10, 8, 8))
    leaves = np.empty((cap, NV, 2)); codes = np.empty(cap, dtype=np.int64); nl = 0; nbox = 0
    while sp > 0:
        sp -= 1
        lo = stack_lo[sp].copy(); hi = stack_hi[sp].copy()
        lo_orig = lo.copy(); hi_orig = hi.copy()
        nbox += 1
        if nbox > maxboxes: break
        code = -1
        if not contract(lo, hi):
            code = 100
        elif K.shape[0] > 0 and inside(lo, hi, K) > 0:
            code = 200
        else:
            c = exclude(lo, hi, S)
            if c > 0: code = c
        if code >= 0:
            if nl < cap and np.random.random() < rate:
                for k in range(NV):
                    leaves[nl, k, 0] = lo_orig[k]; leaves[nl, k, 1] = hi_orig[k]
                codes[nl] = code; nl += 1
            continue
        w = 0.0; kk = 0
        for k in range(NV):
            if hi[k] - lo[k] > w: w = hi[k] - lo[k]; kk = k
        if w < minw: continue
        mid = 0.5 * (lo[kk] + hi[kk])
        stack_lo[sp] = lo; stack_hi[sp] = hi; stack_hi[sp, kk] = mid; sp += 1
        stack_lo[sp] = lo; stack_hi[sp] = hi; stack_lo[sp, kk] = mid; sp += 1
    return leaves[:nl], codes[:nl], nbox

if __name__ == '__main__':
    rundir, out = sys.argv[1], sys.argv[2]
    nch = int(sys.argv[3]); rate = float(sys.argv[4]); seed = int(sys.argv[5])
    C = np.load(rundir + '/chunks.npy'); K = np.load('kboxes.npy')
    rng = np.random.default_rng(seed)
    ids = rng.choice(len(C), nch, replace=False)
    L = []; Cd = []; Id = []
    for i in ids:
        lv, cd, nb_ = run_sample(C[i][:, 0].copy(), C[i][:, 1].copy(), K, 1e-9, 3_000_000, rate, int(seed * 1000 + i), 20000)
        L.append(lv); Cd.append(cd); Id += [i] * len(cd)
        print('chunk', i, 'boxes', nb_, 'sampled', len(cd), flush=True)
    np.savez(out, leaves=np.concatenate(L), codes=np.concatenate(Cd), chunk=np.array(Id))
