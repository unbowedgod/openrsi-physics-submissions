"""General Choi-state evaluator and converter to an [[n,1]] code (checker format).

A protocol = (psi, j, corners): psi an N-qubit stabilizer state given by N signed Pauli generators,
j the output qubit, corners[i] in {+-1}^3 the input Bloch direction on qubit i != j (length t*sqrt3).
  out_Q(t) = sum_{g in Stab(psi), g_j = Q} lambda(g) prod_{i != j, g_i != I} corners[i][g_i] t
The physical code is S_code = {g_in : g_in (x) I_j in Stab(psi)} on the inputs, with inputs at
Bloch vectors t*corners[i]; out_Q/out_I = <L_Q> with L_Q (x) Q in Stab(psi).
choi_to_code rotates every input corner to (1,1,1) by a proper octahedral rotation, giving
stabilizer strings for the checker (all inputs rho_T(r) with Bloch r(1,1,1)/sqrt3).
"""
import itertools
import numpy as np
from stab import parse, mul, herm_sign, sympl, gf2_rank, code_polys

LETTERS = 'IXYZ'
IDX = {'X': 0, 'Y': 1, 'Z': 2}


def to_string(g, n):
    k, x, z = g
    lam = herm_sign(g)
    s = '+' if lam == 1 else '-'
    for i in range(n):
        a, b = (x >> i) & 1, (z >> i) & 1
        s += 'IXZY'[a + 2 * b]
    return s


def group_elements(gens):
    els = [(0, 0, 0)]
    for g in gens:
        els = els + [mul(e, g) for e in els]
    return els


def letter(g, i):
    a, b = (g[1] >> i) & 1, (g[2] >> i) & 1
    return 'IXZY'[a + 2 * b]


def choi_polys(gen_strings, j, corners):
    gens = [parse(s)[0] for s in gen_strings]
    N = len(gen_strings[0].lstrip('+-'))
    assert len(gens) == N and gf2_rank([g[1] | (g[2] << N) for g in gens]) == N
    for a, b in itertools.combinations(gens, 2):
        assert sympl(a, b) == 0
    polys = {Q: [0] * (N) for Q in 'IXYZ'}
    for g in group_elements(gens):
        lam = herm_sign(g)
        Q = letter(g, j)
        coef = lam
        w = 0
        for i in range(N):
            if i == j:
                continue
            L = letter(g, i)
            if L != 'I':
                coef *= corners[i][IDX[L]]
                w += 1
        polys[Q][w] += coef
    return polys


def t_axis(polys):
    """best orientation s (fixed by the pure point t=1/sqrt3), numerator s.(X,Y,Z), denominator 3*D."""
    import math
    t1 = 1 / math.sqrt(3)
    ev = lambda c, t: sum(ci * t ** i for i, ci in enumerate(c))
    best = None
    for s in itertools.product((1, -1), repeat=3):
        num = [s[0] * a + s[1] * b + s[2] * c for a, b, c in zip(polys['X'], polys['Y'], polys['Z'])]
        v = ev(num, t1) / (3 * ev(polys['I'], t1))
        if best is None or v > best[0] + 1e-15:
            best = (v, s, num)
    return best


# proper octahedral rotations: signed permutation matrices with det +1
def rotations():
    out = []
    for perm in itertools.permutations(range(3)):
        for sg in itertools.product((1, -1), repeat=3):
            R = np.zeros((3, 3), dtype=int)
            for r in range(3):
                R[r, perm[r]] = sg[r]
            if round(np.linalg.det(R)) == 1:
                out.append(R)
    return out


ROT = rotations()
LIDX = {'X': 0, 'Y': 1, 'Z': 2}
LNAME = 'XYZ'


def rot_for_corner(d):
    for R in ROT:
        if tuple(R @ np.array([1, 1, 1])) == tuple(d):
            return R
    raise ValueError


def choi_to_code(gen_strings, j, corners):
    """Return (code_strings, n) for checker: inputs all at (1,1,1)."""
    gens = [parse(s)[0] for s in gen_strings]
    N = len(gen_strings[0].lstrip('+-'))
    # subgroup with identity at j: gaussian elimination on bits (x_j, z_j)
    rows = list(gens)
    piv = []
    for bit in ('x', 'z'):
        sel = None
        for idx, g in enumerate(rows):
            if idx in piv:
                continue
            v = (g[1] >> j) & 1 if bit == 'x' else (g[2] >> j) & 1
            if v:
                sel = idx
                break
        if sel is None:
            continue
        piv.append(sel)
        for idx in range(len(rows)):
            if idx != sel:
                v = (rows[idx][1] >> j) & 1 if bit == 'x' else (rows[idx][2] >> j) & 1
                if v:
                    rows[idx] = mul(rows[idx], rows[sel])
    assert len(piv) == 2, "output qubit not maximally entangled"
    sub = [rows[i] for i in range(len(rows)) if i not in piv]
    # all sub elements have I at j now? (x_j,z_j) both eliminated
    for g in sub:
        assert ((g[1] >> j) & 1) == 0 and ((g[2] >> j) & 1) == 0
    inputs = [i for i in range(N) if i != j]
    out = []
    for g in sub:
        lam = herm_sign(g)
        sgn = lam
        letters = []
        for i in inputs:
            L = letter(g, i)
            if L == 'I':
                letters.append('I')
                continue
            # physical input at corner d = R (1,1,1); code' = U^dag g U: letter vector e_L -> R^T e_L
            R = rot_for_corner(corners[i])
            v = R.T @ np.eye(3, dtype=int)[LIDX[L]]
            k = int(np.nonzero(v)[0][0])
            sgn *= int(v[k])
            letters.append(LNAME[k])
        out.append(('+' if sgn == 1 else '-') + ''.join(letters))
    return out


def m3_state_generators(rows, N):
    """Signed generators of the M3 Choi state |C> (Rall's rule lambda = (-1)^{wt/2})."""
    def vec_to_xz(r):
        x = z = 0
        for i, a in enumerate(r):
            ax, az = {0: (0, 0), 1: (1, 0), 2: (0, 1), 3: (1, 1)}[a]
            x |= ax << i
            z |= az << i
        return x, z
    gens = []
    for r in rows:
        for mulw in (False, True):
            x, z = vec_to_xz(r)
            if mulw:
                # multiply by w: per qubit (x,z) -> (z, x^z)
                x, z = z, x ^ z
            w = bin(x | z).count('1')
            assert w % 2 == 0
            lam = 1 if w % 4 == 0 else -1
            k = (0 if lam == 1 else 2) + bin(x & z).count('1')
            gens.append((k % 4, x, z))
    # validate Rall's rule on the whole group
    for e in group_elements(gens) if N <= 16 else []:
        w = bin(e[1] | e[2]).count('1')
        assert herm_sign(e) == (1 if w % 4 == 0 else -1), "Rall rule inconsistent"
    return [to_string(g, N) for g in gens]


if __name__ == '__main__':
    import os, sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from m3scan import load_magma
    codes = load_magma(os.path.join(os.environ.get('P6_DB', 'data/munemasa/'), '6.magma'))
    N, rows = codes[1]
    G = m3_state_generators(rows, N)
    print('hexacode Choi gens', G)
    corners = {i: (1, 1, 1) for i in range(N)}
    P = choi_polys(G, 0, corners)
    print(P)
    print(t_axis(P))
    code = choi_to_code(G, 0, corners)
    print(code)
    n, WI, WX, WY, WZ = code_polys(code)
    print(WI, WX, WY, WZ)
