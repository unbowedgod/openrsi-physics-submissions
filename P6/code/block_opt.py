"""Block coordinate ascent over input corner signs for a fixed stabilizer Choi state and output j.
Each block step optimizes ALL 2^n masks of one sign component (X, Y or Z signs) exactly via WHT."""
import sys, math, json, time
import numpy as np
import numba as nb
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from gen_eval import popc, gen_ratio, tpow, arrays


@nb.njit(cache=True)
def wht(a):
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
def compress(m, j):
    low = (1 << j) - 1
    return (m & low) | ((m >> 1) & ~low)


@nb.njit(cache=True)
def block(gk, gx, gz, N, j, SX, SY, SZ, which, tp, c7):
    """which = 0: optimize SX; 1: SY; 2: SZ. returns best ratio and the new full-width mask."""
    n = N - 1
    H = np.zeros((4, 1 << n))
    m = gx.shape[0]
    inmask = ((1 << N) - 1) & ~(1 << j)
    bj = 1 << j
    k = 0
    x = 0
    z = 0
    for it in range(1 << m):
        if it > 0:
            v = 0
            q = it
            while (q & 1) == 0:
                q >>= 1
                v += 1
            k = (k + gk[v] + 2 * popc(z & gx[v])) & 3
            x ^= gx[v]
            z ^= gz[v]
        e = (k - popc(x & z)) & 3
        ph = 0 if e == 0 else 1
        xin = x & inmask
        zin = z & inmask
        mX = xin & ~zin
        mY = xin & zin
        mZ = ~xin & zin & inmask
        if which == 0:
            ph += popc(mY & SY) + popc(mZ & SZ)
            idx = compress(mX, j)
        elif which == 1:
            ph += popc(mX & SX) + popc(mZ & SZ)
            idx = compress(mY, j)
        else:
            ph += popc(mX & SX) + popc(mY & SY)
            idx = compress(mZ, j)
        val = tp[popc(xin | zin)]
        if ph & 1:
            val = -val
        xo = (x & bj) != 0
        zo = (z & bj) != 0
        if (not xo) and (not zo):
            H[0, idx] += val
        elif xo and (not zo):
            H[1, idx] += val
        elif xo and zo:
            H[2, idx] += val
        else:
            H[3, idx] += val
    for r in range(4):
        wht(H[r])
    best = -1.0
    arg = 0
    for K in range(1 << n):
        d = H[0, K]
        if d > 0:
            rr = c7 * (abs(H[1, K]) + abs(H[2, K]) + abs(H[3, K])) / (3.0 * d)
            if rr > best:
                best = rr
                arg = K
    # expand arg (n bits, j removed) to full width
    low = (1 << j) - 1
    full = (arg & low) | ((arg & ~low) << 1)
    return best, full


def ascend(gk, gx, gz, N, j, SX, SY, SZ, tp, c7, rounds=12):
    cur = gen_ratio(gk, gx, gz, N, j, SX, SY, SZ, tp, c7)
    for r in range(rounds):
        improved = False
        for which in (0, 1, 2):
            b, full = block(gk, gx, gz, N, j, SX, SY, SZ, which, tp, c7)
            if b > cur + 1e-13:
                cur = b
                improved = True
                if which == 0:
                    SX = full
                elif which == 1:
                    SY = full
                else:
                    SZ = full
        if not improved:
            break
    return cur, SX, SY, SZ
