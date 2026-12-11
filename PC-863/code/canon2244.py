"""Canonical form / stabilizer for facets of L(2,2,4,4) via slack tensors T[a0,a1,b0,b1].
Group: independent S4 on each axis, swap axes (0,1), swap (2,3), swap pairs (01)<->(23). Order 2,654,208."""
import itertools, numpy as np
from math import factorial
P4 = np.array(list(itertools.permutations(range(4))), dtype=np.int64)   # 24
AXP = []
for sw in (False, True):
    for sa in (False, True):
        for sb in (False, True):
            ax = [0, 1, 2, 3]
            if sa: ax[0], ax[1] = ax[1], ax[0]
            if sb: ax[2], ax[3] = ax[3], ax[2]
            if sw: ax = ax[2:] + ax[:2]
            AXP.append(tuple(ax))
GROUP_ORDER = 8 * 24 ** 4
# index arrays for all (p0,p1,p2) in 24^3 : gather T'[i0,i1,i2,:] = T[p0[i0],p1[i1],p2[i2],:]
I0, I1, I2 = np.meshgrid(np.arange(24), np.arange(24), np.arange(24), indexing='ij')
I0, I1, I2 = I0.ravel(), I1.ravel(), I2.ravel()
def _cands(T):
    """Yield (axisperm index, array (13824,4,64) uint8 of slices along axis 3 as outer)"""
    for k, ax in enumerate(AXP):
        U = np.transpose(T, ax)                      # U[i0,i1,i2,i3]
        # gather with perms on axes 0..2
        a = U[P4[I0][:, :, None, None], P4[I1][:, None, :, None], P4[I2][:, None, None, :], :]  # (N,4,4,4,4)
        a = np.moveaxis(a, 4, 1).reshape(len(I0), 4, 64)
        yield k, a
def _sorted_rows(a):
    v = np.ascontiguousarray(a).view(np.dtype((np.void, 64)))[..., 0]   # (N,4) void
    v = np.sort(v, axis=1)
    return v.view(np.uint8).reshape(a.shape[0], 256)
def canon(S):
    """S: slack vector length 256 (index fa*16+fb, fa=a0*4+a1, fb=b0*4+b1), nonneg ints < 256.
    Returns (canonical bytes, stabilizer order)."""
    T = np.asarray(S, dtype=np.uint8).reshape(4, 4, 4, 4)
    best = None; base = None; cnt = 0
    for k, a in _cands(T):
        rows = _sorted_rows(a)
        rb = rows.view(np.dtype((np.void, 256)))[:, 0]
        m = np.sort(rb)[0]
        if best is None or bytes(m) < best: best = bytes(m)
        if base is None:
            # identity candidate: axis perm 0 identity, perms identity -> index 0
            base = rb[0]
        cnt += int((rb == base).sum())
    # multiplicity factor along axis 3 for S itself
    T3 = np.moveaxis(T, 3, 0).reshape(4, 64)
    _, mult = np.unique(T3, axis=0, return_counts=True)
    f = 1
    for m in mult: f *= factorial(int(m))
    return best, cnt * f
def stabilizer_elements(S, limit=None):
    """Explicit stabilizer elements as (axisperm, p0,p1,p2,p3) acting T'= transpose(T,ax)[p0,p1,p2,p3]."""
    T = np.asarray(S, dtype=np.uint8).reshape(4, 4, 4, 4)
    out = []
    for k, ax in enumerate(AXP):
        U = np.transpose(T, ax)
        for p0 in P4:
            for p1 in P4:
                U01 = U[p0][:, p1]
                for p2 in P4:
                    U012 = U01[:, :, p2]
                    for p3 in P4:
                        if np.array_equal(U012[:, :, :, p3], T):
                            out.append((ax, tuple(p0), tuple(p1), tuple(p2), tuple(p3)))
                            if limit and len(out) >= limit: return out
    return out
def apply(T, g):
    ax, p0, p1, p2, p3 = g
    return np.transpose(T, ax)[list(p0)][:, list(p1)][:, :, list(p2)][:, :, :, list(p3)]

def stabilizer_fast(S):
    """All stabilizer elements (ax, p0,p1,p2,p3) of slack tensor, vectorized."""
    T = np.asarray(S, dtype=np.uint8).reshape(4, 4, 4, 4)
    T3 = np.moveaxis(T, 3, 0).reshape(4, 64)          # slices along axis 3
    out = []
    for k, a in _cands(T):                              # a: (N,4,64) slices along (permuted) axis 3
        # need p3 with a[n, p3[j]] == T3[j] for all j
        eq = (a[:, :, None, :] == T3[None, None, :, :]).all(axis=3)   # (N, 4 src, 4 dst)
        ok = eq.any(axis=1).all(axis=1)
        for n in np.nonzero(ok)[0]:
            for p3 in P4:
                if all(eq[n, p3[j], j] for j in range(4)):
                    out.append((AXP[k], tuple(P4[I0[n]]), tuple(P4[I1[n]]), tuple(P4[I2[n]]), tuple(p3)))
    return out
