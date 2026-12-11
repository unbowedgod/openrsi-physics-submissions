"""Exact (int64) twisted-M3 scan at t* = 1/sqrt7.
All codeword weights are even, so with P = 7^{N/2}:
  D''(K) = sum_{c_j=0} lambda(c) 7^{(N-wt)/2} (-1)^{|supp c & K|}      = P * D(t*)
  L''(K) = sum_{c_j=1} lambda(c) 7^{(N-wt)/2} (-1)^{|supp c & K|}      = P * L(t*)/sqrt7
ratio |L|/(t* D) = 7 |L''| / D''.  Beat sqrt(3/7) at r* requires 7|L''| > D''.
"""
import os, sys, json, time
import numpy as np
import numba as nb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from m3scan import load_magma, code_generators, popc


@nb.njit(cache=True)
def accumulate_int(gx, gz, N, j, h0, h1):
    m = gx.shape[0]
    x = 0
    z = 0
    p7 = np.empty(N + 1, dtype=np.int64)
    p7[0] = 1
    for i in range(1, N + 1):
        p7[i] = p7[i - 1] * 7
    lowmask = (1 << j) - 1
    bj = 1 << j
    bad = 0
    total = np.int64(1) << np.int64(m)
    for it in range(total):
        if it > 0:
            k = 0
            v = it
            while (v & 1) == 0:
                v >>= 1
                k += 1
            x ^= gx[k]
            z ^= gz[k]
        s = x | z
        w = popc(s)
        if w & 1:
            bad += 1
            continue
        val = p7[(N - w) >> 1]
        if (w & 3) != 0:
            val = -val
        xj = (x & bj) != 0
        zj = (z & bj) != 0
        msk = (s & lowmask) | ((s >> 1) & ~lowmask)
        if (not xj) and (not zj):
            h0[msk] += val
        elif xj and (not zj):
            h1[msk] += val
    return bad


@nb.njit(cache=True)
def wht_int(a):
    n = a.shape[0]
    h = 1
    while h < n:
        for i in range(0, n, 2 * h):
            for k in range(i, i + h):
                u = a[k]
                v = a[k + h]
                a[k] = u + v
                a[k + h] = u - v
        h *= 2


@nb.njit(cache=True)
def compare(D, L):
    """count K with 7|L| > D (beat), == D (tie), D <= 0 (bad); best ratio as float; argbest."""
    beat = 0
    tie = 0
    nonpos = 0
    best = -1.0
    arg = -1
    below = -1.0
    argb = -1
    for K in range(D.shape[0]):
        d = D[K]
        l = L[K]
        if l < 0:
            l = -l
        if d <= 0:
            nonpos += 1
            continue
        lhs = 7 * l
        if lhs > d:
            beat += 1
        elif lhs == d:
            tie += 1
        r = lhs / d
        if r > best:
            best = r
            arg = K
        if lhs < d and r > below:
            below = r
            argb = K
    return beat, tie, nonpos, best, arg, below, argb


def scan_exact(rows, N):
    gx, gz = code_generators(rows, N)
    n = N - 1
    out = []
    for j in range(N):
        h0 = np.zeros(1 << n, dtype=np.int64)
        h1 = np.zeros(1 << n, dtype=np.int64)
        bad = accumulate_int(gx, gz, N, j, h0, h1)
        assert bad == 0
        # overflow guard: sum of |entries| bounds every WHT output
        assert np.abs(h0).sum() < 2**62 // 8 and np.abs(h1).sum() < 2**62 // 8
        wht_int(h0)
        wht_int(h1)
        beat, tie, nonpos, best, arg, below, argb = compare(h0, h1)
        out.append((j, beat, tie, nonpos, best, arg, below, argb))
    return out


if __name__ == '__main__':
    path, ns, sl, outp = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    done = set()
    try:
        for l in open(outp):
            done.add(json.loads(l)['code'])
    except FileNotFoundError:
        pass
    codes = load_magma(path)
    f = open(outp, 'a')
    t0 = time.time()
    for ci, (N, rows) in enumerate(codes):
        if ci % ns != sl or ci in done:
            continue
        res = scan_exact(rows, N)
        f.write(json.dumps({'code': ci, 'N': N, 'beat': sum(r[1] for r in res), 'tie': sum(r[2] for r in res),
                            'nonpos': sum(r[3] for r in res), 'best': max(r[4] for r in res), 'below': max(r[6] for r in res),
                            'per_output': res}) + '\n')
        f.flush()
    print('done', path, sl, time.time() - t0)
