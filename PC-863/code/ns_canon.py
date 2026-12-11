"""Canonical form of NS(2,2,4,4) points (64 probabilities) under party swap, setting swaps and outcome
relabellings. M[(x,a),(y,b)] = p(ab|xy); Alice ops permute rows, Bob ops permute columns.
For each (transpose?, row op) the lexicographically least column-major arrangement is obtained by sorting
the 4 columns inside each Bob-setting block and ordering the two blocks."""
import itertools, numpy as np
P4 = list(itertools.permutations(range(4)))
ROWOPS = []
for sx in ((0, 1), (1, 0)):
    for s0 in P4:
        for s1 in P4:
            sig = (s0, s1)
            # new row (x, a) takes old row (sx[x], sig[x][a])
            ROWOPS.append([sx[x] * 4 + sig[x][a] for x in range(2) for a in range(4)])
ROWOPS = np.array(ROWOPS)
def to_matrix(p):  # p: dict or list over coords (a,b,x,y) in order x,y,a,b
    M = np.zeros((8, 8), dtype=np.int64)
    k = 0
    for x in range(2):
        for y in range(2):
            for a in range(4):
                for b in range(4):
                    M[x * 4 + a, y * 4 + b] = p[k]; k += 1
    return M
def _lexle(b0, b1):
    d = b0 != b1
    first = np.where(d.any(axis=1), d.argmax(axis=1), 0)
    r = np.arange(len(b0))
    return b0[r, first] <= b1[r, first]
def canon_ns(M):
    """M: 8x8 nonnegative integers < 256."""
    M = np.asarray(M, dtype=np.uint8)
    best = None
    for MM in (M, M.T):
        R = MM[ROWOPS]
        cols = np.ascontiguousarray(np.transpose(R, (0, 2, 1)))
        blocks = []
        for blk in (cols[:, 0:4, :], cols[:, 4:8, :]):
            v = np.ascontiguousarray(blk).view(np.dtype((np.void, 8)))[..., 0]
            v = np.sort(v, axis=1)
            blocks.append(np.ascontiguousarray(v).view(np.uint8).reshape(len(R), 32))
        b0, b1 = blocks
        le = _lexle(b0, b1)[:, None]
        cand = np.hstack([np.where(le, b0, b1), np.where(le, b1, b0)])
        cv = np.ascontiguousarray(cand).view(np.dtype((np.void, 64)))[:, 0]
        m = bytes(np.sort(cv)[0])
        if best is None or m < best: best = m
    return best
