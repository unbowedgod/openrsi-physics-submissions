"""Generic stabilizer-state Choi evaluator (numba) + stabilizer contraction of tensor networks.

State: N commuting independent generators, each i^k X^x Z^z (k, x, z ints).
Output qubit j; input corner sign masks SX, SY, SZ (bit i set = that Bloch component negative).
Returns D, X, Y, Z at t (floats) summed over all 2^N group elements.
"""
import math
import numpy as np
import numba as nb
from stab import parse, mul, herm_sign, sympl

TSTAR = 1.0 / math.sqrt(7.0)


@nb.njit(cache=True)
def popc(v):
    v = v - ((v >> 1) & 0x5555555555555555)
    v = (v & 0x3333333333333333) + ((v >> 2) & 0x3333333333333333)
    v = (v + (v >> 4)) & 0x0F0F0F0F0F0F0F0F
    return ((v * 0x0101010101010101) & 0x7FFFFFFFFFFFFFFF) >> 56


@nb.njit(cache=True)
def gen_evaluate(gk, gx, gz, N, j, SX, SY, SZ, tp):
    m = gx.shape[0]
    inmask = ((1 << N) - 1) & ~(1 << j)
    bj = 1 << j
    k = 0
    x = 0
    z = 0
    D = 0.0
    Xo = 0.0
    Yo = 0.0
    Zo = 0.0
    total = 1 << m
    for it in range(total):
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
        ph = 0 if e == 0 else 1  # e must be 0 or 2
        xin = x & inmask
        zin = z & inmask
        ph += popc(xin & ~zin & SX) + popc(xin & zin & SY) + popc(~xin & zin & SZ)
        sg = 1.0 if (ph & 1) == 0 else -1.0
        val = sg * tp[popc(xin | zin)]
        xo = (x & bj) != 0
        zo = (z & bj) != 0
        if (not xo) and (not zo):
            D += val
        elif xo and (not zo):
            Xo += val
        elif (not xo) and zo:
            Zo += val
        else:
            Yo += val
    return D, Xo, Yo, Zo


@nb.njit(cache=True)
def gen_ratio(gk, gx, gz, N, j, SX, SY, SZ, tp, c7):
    D, X, Y, Z = gen_evaluate(gk, gx, gz, N, j, SX, SY, SZ, tp)
    if D <= 1e-300:
        return -1.0
    return c7 * (abs(X) + abs(Y) + abs(Z)) / (3.0 * D)


@nb.njit(cache=True)
def corner_anneal(gk, gx, gz, N, j, tp, c7, iters, T0, T1, seed, SX, SY, SZ):
    np.random.seed(seed)
    inputs = np.empty(N - 1, dtype=np.int64)
    c = 0
    for i in range(N):
        if i != j:
            inputs[c] = i
            c += 1
    cur = gen_ratio(gk, gx, gz, N, j, SX, SY, SZ, tp, c7)
    best = cur
    bS = (SX, SY, SZ)
    for it in range(iters):
        T = T0 * (T1 / T0) ** (it / iters)
        i = inputs[np.random.randint(0, N - 1)]
        cc = np.random.randint(0, 3)
        nSX, nSY, nSZ = SX, SY, SZ
        if cc == 0:
            nSX ^= (1 << i)
        elif cc == 1:
            nSY ^= (1 << i)
        else:
            nSZ ^= (1 << i)
        new = gen_ratio(gk, gx, gz, N, j, nSX, nSY, nSZ, tp, c7)
        if new >= cur or np.random.random() < math.exp((new - cur) / T):
            cur = new
            SX, SY, SZ = nSX, nSY, nSZ
            if cur > best:
                best = cur
                bS = (SX, SY, SZ)
    return best, bS[0], bS[1], bS[2]


def tpow(N, t=TSTAR):
    tp = np.empty(N + 2)
    tp[0] = 1.0
    for i in range(1, N + 2):
        tp[i] = tp[i - 1] * t
    return tp


def arrays(gens):
    gk = np.array([g[0] for g in gens], dtype=np.int64)
    gx = np.array([g[1] for g in gens], dtype=np.int64)
    gz = np.array([g[2] for g in gens], dtype=np.int64)
    return gk, gx, gz


# ---------------- stabilizer tableau utilities (python ints) ----------------

def herm(x, z, lam=1):
    """element lam * sigma(x,z) in i^k X^x Z^z form."""
    k = (0 if lam == 1 else 2) + bin(x & z).count('1')
    return (k % 4, x, z)


def reduce_basis(gens):
    """Return an independent generating set (GF(2) elimination with phase tracking)."""
    out = []
    pivs = []
    for g in gens:
        for (p, b) in zip(pivs, out):
            v = g[1] | (g[2] << 64)
            if (v >> p) & 1:
                g = mul(g, b)
        v = g[1] | (g[2] << 64)
        if v == 0:
            if g[0] % 4 != 0:
                return None  # -I in group: inconsistent
            continue
        p = (v & -v).bit_length() - 1
        # eliminate p from existing
        for idx in range(len(out)):
            vb = out[idx][1] | (out[idx][2] << 64)
            if (vb >> p) & 1:
                out[idx] = mul(out[idx], g)
        out.append(g)
        pivs.append(p)
    return out


def bell_contract(gens, a, b):
    """Postselect qubits a,b on |Phi+> (stabilized by X_aX_b, Z_aZ_b) and remove them.
    gens: generators of a pure state on qubits (bitmasks). Returns new gens on the remaining qubits
    (bit positions compacted), or None if probability zero."""
    XX = herm((1 << a) | (1 << b), 0)
    ZZ = herm(0, (1 << a) | (1 << b))
    gens = list(gens)
    for P in (XX, ZZ):
        anti = [i for i, g in enumerate(gens) if sympl(g, P)]
        if not anti:
            # P or -P in the group: check sign by expressing P via gens (search)
            pass
        else:
            i0 = anti[0]
            g0 = gens[i0]
            for i in anti[1:]:
                gens[i] = mul(gens[i], g0)
            gens[i0] = P
    # now gens generate group containing XX and ZZ (if consistent)
    # check consistency: group must not contain -XX or -ZZ: reduce
    red = reduce_basis(gens + [XX, ZZ])
    if red is None or len(red) != len(gens):
        return None
    # elements with identity on a,b: eliminate a,b bits using XX, ZZ and the anticommuting structure
    mask_ab = (1 << a) | (1 << b)
    newg = []
    for g in red:
        # multiply by XX / ZZ to clear: on qubits a,b the restriction must be in {II, XX, YY, ZZ} (commutes)
        if (g[1] & mask_ab) == mask_ab:
            g = mul(g, XX)
        if (g[2] & mask_ab) == mask_ab:
            g = mul(g, ZZ)
        if (g[1] & mask_ab) or (g[2] & mask_ab):
            continue  # this is XX or ZZ itself or a combination; drop (generators of the Bell pair)
        newg.append(g)
    newg = reduce_basis(newg)
    if newg is None:
        return None

    def compact(v):
        out = 0
        pos = 0
        for q in range(v.bit_length() + 2):
            if q in (a, b):
                continue
            if (v >> q) & 1:
                out |= 1 << pos
            pos += 1
        return out
    res = []
    for g in newg:
        k, x, z = g
        res.append((k, compact(x), compact(z)))
    return res
