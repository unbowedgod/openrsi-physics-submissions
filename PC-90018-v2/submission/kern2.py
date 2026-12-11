import numpy as np, numba as nb
@nb.njit(parallel=True, cache=False)
def apply_k2(v, wp, wm, mats, dims, out, CB):
    """out[s] = sum_e W_e[s] * (kron_ax mats[2d+e,ax]) v[2f+e], s=d*HALF+f. Column-blocked, long inner loops."""
    N, T = v.shape; HALF = N // 2; k = dims.shape[0]
    nblk = (HALF + CB - 1) // CB
    for job in nb.prange(2 * nblk):
        d = job // nblk; f0 = (job - d * nblk) * CB; nc = min(CB, HALF - f0)
        a = np.empty(T * nc); b = np.empty(T * nc)
        for ei in range(2):
            for c in range(nc):
                src = 2 * (f0 + c) + ei
                for x in range(T): a[x * nc + c] = v[src, x]
            post = T; pre = 1
            for ax in range(k):
                D = dims[ax]; post = post // D; L = post * nc
                for p in range(pre):
                    for i in range(D):
                        bo = (p * D + i) * L
                        for x in range(L): b[bo + x] = 0.0
                        for j in range(D):
                            cc = mats[2 * d + ei, ax, i, j]
                            if cc != 0.0:
                                bi = (p * D + j) * L
                                for x in range(L): b[bo + x] += cc * a[bi + x]
                pre = pre * D
                a, b = b, a
            for c in range(nc):
                s = d * HALF + f0 + c
                ww = wp[s] if ei == 1 else wm[s]
                if ei == 0:
                    for x in range(T): out[s, x] = ww * a[x * nc + c]
                else:
                    for x in range(T): out[s, x] += ww * a[x * nc + c]
