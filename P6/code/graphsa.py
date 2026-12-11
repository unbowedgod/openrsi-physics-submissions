"""General (no symmetry) search over graph-state Choi tensors.

Graph G on N vertices (adjacency rows adj[v] as int64 bitmasks), output vertex o = 0.
Stabilizer element for s in F2^N: X^s Z^{Gs}, sign (-1)^{e(s) + |s & Gs|/2} (Hermitian letters).
Input i != 0 has corner signs (sx_i, sy_i, sz_i); masks SX, SY, SZ have bit i set if that sign is -1.
  out_Q = sum_{s: letter_0(s) = Q} sign(s) * prod corner signs * t^{wt_in(s)}
T-axis ratio  R = sqrt7 (|X|+|Y|+|Z|) / (3 D)  at t = t* = 1/sqrt7  (R > 1 needed to beat sqrt(3/7)).
"""
import math, sys, time, json
import numpy as np
import numba as nb

TSTAR = 1.0 / math.sqrt(7.0)


@nb.njit(cache=True)
def popc(v):
    v = v - ((v >> 1) & 0x5555555555555555)
    v = (v & 0x3333333333333333) + ((v >> 2) & 0x3333333333333333)
    v = (v + (v >> 4)) & 0x0F0F0F0F0F0F0F0F
    return ((v * 0x0101010101010101) & 0x7FFFFFFFFFFFFFFF) >> 56


@nb.njit(cache=True)
def evaluate(adj, N, SX, SY, SZ, tp):
    """returns D, X, Y, Z (floats) for output vertex 0."""
    inmask = ((1 << N) - 1) & ~1
    s = 0
    z = 0
    e = 0
    D = 0.0
    Xo = 0.0
    Yo = 0.0
    Zo = 0.0
    total = 1 << N
    for it in range(total):
        if it > 0:
            v = 0
            q = it
            while (q & 1) == 0:
                q >>= 1
                v += 1
            bv = 1 << v
            if s & bv:
                s ^= bv
                e -= popc(adj[v] & s)
            else:
                e += popc(adj[v] & s)
                s ^= bv
            z ^= adj[v]
        sz_ = s & z
        ph = e + (popc(sz_) >> 1)
        sin = s & inmask
        zin = z & inmask
        ph += popc(sin & ~zin & SX) + popc(sin & zin & SY) + popc(~sin & zin & SZ)
        sg = 1.0 if (ph & 1) == 0 else -1.0
        w = popc(sin | zin)
        val = sg * tp[w]
        so = s & 1
        zo = z & 1
        if so == 0 and zo == 0:
            D += val
        elif so == 1 and zo == 0:
            Xo += val
        elif so == 0 and zo == 1:
            Zo += val
        else:
            Yo += val
    return D, Xo, Yo, Zo


@nb.njit(cache=True)
def ratio(adj, N, SX, SY, SZ, tp, c7):
    D, X, Y, Z = evaluate(adj, N, SX, SY, SZ, tp)
    if D <= 0:
        return -1.0
    return c7 * (abs(X) + abs(Y) + abs(Z)) / (3.0 * D)


@nb.njit(cache=True)
def anneal(adj0, N, SX0, SY0, SZ0, tp, c7, iters, T0, T1, seed):
    np.random.seed(seed)
    adj = adj0.copy()
    SX = SX0
    SY = SY0
    SZ = SZ0
    cur = ratio(adj, N, SX, SY, SZ, tp, c7)
    best = cur
    badj = adj.copy()
    bSX = SX
    bSY = SY
    bSZ = SZ
    for k in range(iters):
        T = T0 * (T1 / T0) ** (k / iters)
        mv = np.random.randint(0, 2)
        if mv == 0:
            a = np.random.randint(0, N)
            b = np.random.randint(0, N - 1)
            if b >= a:
                b += 1
            adj[a] ^= (1 << b)
            adj[b] ^= (1 << a)
            new = ratio(adj, N, SX, SY, SZ, tp, c7)
            if new >= cur or np.random.random() < math.exp((new - cur) / T):
                cur = new
            else:
                adj[a] ^= (1 << b)
                adj[b] ^= (1 << a)
        else:
            i = np.random.randint(1, N)
            c = np.random.randint(0, 3)
            nSX, nSY, nSZ = SX, SY, SZ
            if c == 0:
                nSX ^= (1 << i)
            elif c == 1:
                nSY ^= (1 << i)
            else:
                nSZ ^= (1 << i)
            new = ratio(adj, N, nSX, nSY, nSZ, tp, c7)
            if new >= cur or np.random.random() < math.exp((new - cur) / T):
                cur = new
                SX, SY, SZ = nSX, nSY, nSZ
        if cur > best:
            best = cur
            badj[:] = adj
            bSX, bSY, bSZ = SX, SY, SZ
    return best, badj, bSX, bSY, bSZ


def tpow(N, t=TSTAR):
    tp = np.empty(N + 1)
    tp[0] = 1.0
    for i in range(1, N + 1):
        tp[i] = tp[i - 1] * t
    return tp


def adj_from_edges(N, edges):
    adj = np.zeros(N, dtype=np.int64)
    for a, b in edges:
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    return adj


def graph_gens(adj, N, SX, SY, SZ):
    """Choi stabilizer generators K_v = X_v Z_{N(v)} (signed strings) and corners dict."""
    gens = []
    for v in range(N):
        s = ['I'] * N
        s[v] = 'X'
        for u in range(N):
            if (int(adj[v]) >> u) & 1:
                s[u] = 'Z'
        gens.append('+' + ''.join(s))
    corners = {}
    for i in range(1, N):
        corners[i] = (-1 if (SX >> i) & 1 else 1, -1 if (SY >> i) & 1 else 1, -1 if (SZ >> i) & 1 else 1)
    return gens, corners


@nb.njit(cache=True)
def connected(adj, N):
    seen = 1
    frontier = 1
    while frontier:
        nxt = 0
        f = frontier
        while f:
            v = 0
            q = f & (-f)
            while (q >> v) != 1:
                v += 1
            nxt |= adj[v]
            f &= f - 1
        nxt &= ~seen
        seen |= nxt
        frontier = nxt
    return seen == (1 << N) - 1


@nb.njit(cache=True)
def ratio_conn(adj, N, SX, SY, SZ, tp, c7):
    if not connected(adj, N):
        return -1.0
    return ratio(adj, N, SX, SY, SZ, tp, c7)


@nb.njit(cache=True)
def anneal_conn(adj0, N, SX0, SY0, SZ0, tp, c7, iters, T0, T1, seed):
    np.random.seed(seed)
    adj = adj0.copy()
    SX = SX0
    SY = SY0
    SZ = SZ0
    cur = ratio_conn(adj, N, SX, SY, SZ, tp, c7)
    best = cur
    badj = adj.copy()
    bSX = SX
    bSY = SY
    bSZ = SZ
    for k in range(iters):
        T = T0 * (T1 / T0) ** (k / iters)
        mv = np.random.randint(0, 2)
        if mv == 0:
            a = np.random.randint(0, N)
            b = np.random.randint(0, N - 1)
            if b >= a:
                b += 1
            adj[a] ^= (1 << b)
            adj[b] ^= (1 << a)
            new = ratio_conn(adj, N, SX, SY, SZ, tp, c7)
            if new >= cur or np.random.random() < math.exp((new - cur) / T):
                cur = new
            else:
                adj[a] ^= (1 << b)
                adj[b] ^= (1 << a)
        else:
            i = np.random.randint(1, N)
            c = np.random.randint(0, 3)
            nSX, nSY, nSZ = SX, SY, SZ
            if c == 0:
                nSX ^= (1 << i)
            elif c == 1:
                nSY ^= (1 << i)
            else:
                nSZ ^= (1 << i)
            new = ratio_conn(adj, N, nSX, nSY, nSZ, tp, c7)
            if new >= cur or np.random.random() < math.exp((new - cur) / T):
                cur = new
                SX, SY, SZ = nSX, nSY, nSZ
        if cur > best:
            best = cur
            badj[:] = adj
            bSX, bSY, bSZ = SX, SY, SZ
    return best, badj, bSX, bSY, bSZ
