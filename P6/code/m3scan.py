"""Scan M3 (GF(4)-linear) Choi tensors with 'twisted' inputs.

Family: C = Hermitian self-dual GF(4)-linear code of length N (the Choi stabilizer state, signs by
Rall's rule lambda(c) = (-1)^{wt(c)/2}); output coordinate j; the other n = N-1 coordinates are inputs,
each fed a T-type corner state eps_i * t * (1,1,1), eps_i = +-1 (eps=-1: antipodal state T1).

  D(eps) = sum_{c in C, c_j = 0} lambda(c) t^wt(c)     prod_{i in supp c} eps_i
  L(eps) = sum_{c in C, c_j = 1} lambda(c) t^{wt(c)-1} prod_{i in supp c, i != j} eps_i
  output Bloch vector (L, L, L)/D (M3 symmetry), twirled t_out = s L / D, s = +-1.

Screening value at t* = 1/sqrt7:  ratio = |L|/D / t*   (> 1 needed to beat sqrt(3/7)).
All eps at once by a Walsh-Hadamard transform over the support masks.
"""
import sys, re, math, time, json
import numpy as np
import numba as nb

TSTAR = 1.0 / math.sqrt(7.0)


def gf4_to_xz(a):
    # GF(4) = {0,1,w,w^2}; 0->I, 1->X, w->Z, w^2->Y ; encoded a in {0,1,2,3} with 2=w, 3=w^2
    return {0: (0, 0), 1: (1, 0), 2: (0, 1), 3: (1, 1)}[a]


def mulw(x, z):
    # multiply by w: (x,z) -> (z, x^z)
    return z, x ^ z


@nb.njit(cache=True)
def popc(v):
    # v: int64 >= 0
    v = v - ((v >> 1) & 0x5555555555555555)
    v = (v & 0x3333333333333333) + ((v >> 2) & 0x3333333333333333)
    v = (v + (v >> 4)) & 0x0F0F0F0F0F0F0F0F
    return ((v * 0x0101010101010101) & 0x7FFFFFFFFFFFFFFF) >> 56


@nb.njit(cache=True)
def accumulate(gx, gz, N, j, t, h0, h1):
    """Gray-code enumeration of the additive code spanned by binary generators (gx[k], gz[k]).
    h0[mask] += lambda t^wt for c_j = I ; h1[mask] += lambda t^(wt-1) for c_j = X.
    mask = support with coordinate j removed (bits above j shifted down)."""
    m = gx.shape[0]
    x = 0
    z = 0
    tp = np.empty(N + 1)
    tp[0] = 1.0
    for i in range(1, N + 1):
        tp[i] = tp[i - 1] * t
    lowmask = (1 << j) - 1
    bj = 1 << j
    bad = 0
    total = np.int64(1) << np.int64(m)
    for it in range(total):
        if it > 0:
            # flip generator = index of lowest set bit of it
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
        lam = 1.0 if (w & 3) == 0 else -1.0
        xj = (x & bj) != 0
        zj = (z & bj) != 0
        msk = (s & lowmask) | ((s >> 1) & ~lowmask)
        if (not xj) and (not zj):
            h0[msk] += lam * tp[w]
        elif xj and (not zj):
            h1[msk] += lam * tp[w - 1]
    return bad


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
def best_ratio(D, L, t):
    best = -1e300
    arg = -1
    minD = 1e300
    for K in range(D.shape[0]):
        d = D[K]
        if d < minD:
            minD = d
        if d > 0:
            r = abs(L[K]) / d / t
            if r > best:
                best = r
                arg = K
    return best, arg, minD


def code_generators(rows, N):
    """rows: list of GF(4) vectors (ints 0..3). return binary generator arrays for additive span of
    rows and w*rows."""
    gx, gz = [], []
    for r in rows:
        x = z = 0
        for i, a in enumerate(r):
            ax, az = gf4_to_xz(a)
            x |= ax << i
            z |= az << i
        gx.append(x)
        gz.append(z)
        # w * row
        x2 = z2 = 0
        for i, a in enumerate(r):
            ax, az = gf4_to_xz(a)
            bx, bz = mulw(ax, az)
            x2 |= bx << i
            z2 |= bz << i
        gx.append(x2)
        gz.append(z2)
    return np.array(gx, dtype=np.int64), np.array(gz, dtype=np.int64)


def scan_code(rows, N, t=TSTAR, outputs=None):
    gx, gz = code_generators(rows, N)
    n = N - 1
    res = []
    for j in (range(N) if outputs is None else outputs):
        h0 = np.zeros(1 << n)
        h1 = np.zeros(1 << n)
        bad = accumulate(gx, gz, N, j, t, h0, h1)
        if bad:
            raise ValueError("odd weight codeword: not Hermitian self-orthogonal/even")
        wht(h0)
        wht(h1)
        b, arg, minD = best_ratio(h0, h1, t)
        res.append((b, j, int(arg), float(minD), float(h0[0]), float(h1[0])))
    return res


def parse_magma(path):
    """Parse Munemasa magma files: sequences of generator matrices over GF(4) with w written as 'w'."""
    s = open(path, encoding='latin-1').read()
    return s


if __name__ == '__main__':
    pass


def load_magma(path):
    s = open(path, encoding='latin-1').read()
    codes = []
    for m in re.finditer(r'LinearCode<GF\((?:4|2,2)\),(\d+)\|(.*?)>', s, re.S):
        N = int(m.group(1))
        body = m.group(2)
        rows = []
        for rm in re.finditer(r'\[([^\[\]]*)\]', body):
            toks = [u.strip() for u in rm.group(1).split(',')]
            row = []
            for u in toks:
                u = re.sub(r'\s+', '', u)
                if u == '0':
                    row.append(0)
                elif u == '1':
                    row.append(1)
                elif u == 'w':
                    row.append(2)
                elif u in ('w^2', 'w^-1', '$.1^2'):
                    row.append(3)
                else:
                    raise ValueError('token ' + u)
            assert len(row) == N
            rows.append(row)
        codes.append((N, rows))
    return codes
