"""Margin of the floating-point rank step in run_point.exact_counts: for every block, the smallest singular value
that is counted (> 1e-6) and the largest one that is not (< 1e-10). Weyl: a computed singular value s implies a
true one >= s - ||error||_2, and the entries carry errors ~1e-13, so a large smallest-counted value makes the rank
lower bound safe. usage: python rank_margin.py tmax"""
import sys
import numpy as np
from kim_cert import chain_data, sector_bases
from exact_ops import exact_operators

for t in range(1, int(sys.argv[1]) + 1):
    cd = chain_data(t)
    labels, B = sector_bases(t, cd)
    ops, _ = exact_operators(t, cd)
    smin_counted, smax_dropped, nblk = np.inf, 0.0, 0
    for i, L1 in enumerate(labels):
        for L2 in labels[i:]:
            V1, V2 = B[L1][0], B[L2][0]
            for sgn in (+1, -1):
                vecs = [np.eye(V1.shape[1]).ravel()] if (sgn == 1 and L1 == L2) else []
                for name, s, A in ops:
                    if s == sgn:
                        a = V1.conj().T @ A @ V2
                        if np.linalg.norm(a) > 1e-8:
                            vecs.append(a.ravel())
                if vecs:
                    sv = np.linalg.svd(np.array(vecs), compute_uv=False)
                    if (sv > 1e-6).any():
                        smin_counted = min(smin_counted, sv[sv > 1e-6].min())
                    if (sv <= 1e-6).any():
                        smax_dropped = max(smax_dropped, sv[sv <= 1e-6].max())
            nblk += 1
    print("t=%d blocks=%d smallest counted singular value %.4g, largest dropped %.3g" % (t, nblk, smin_counted, smax_dropped), flush=True)
