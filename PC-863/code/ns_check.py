"""Step (2) of the completeness argument: every nonlocal vertex N of NS(2,2,4,4) violates some facet in
one of the known classes. For each NS vertex (from lrs .ext in CG coords) we write N as an exact affine
combination of deterministic vertices and scan the full group orbit of each known class rep."""
import sys, os, json, itertools, numpy as np
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adm2244 import VCG, NV, D, nullspace_exact
from canon2244 import _cands, P4, AXP, I0, I1, I2
from bellpoly import rank_exact
def read_ext(fn):
    out = []; inb = False
    for l in open(fn):
        l = l.strip()
        if l == 'begin': inb = True; continue
        if l == 'end': break
        if inb and l and l[0] in '01' and not l.startswith('***'):
            t = l.split()
            if len(t) == D + 1 and t[0] == '1': out.append([Fraction(v) for v in t[1:]])
    return out
# affine basis of deterministic vertices
basis = []
for i in range(NV):
    if rank_exact([[1] + list(map(int, VCG[j])) for j in basis + [i]]) > len(basis): basis.append(i)
    if len(basis) == D + 1: break
Bm = [[Fraction(1)] + [Fraction(int(VCG[j][k])) for k in range(D)] for j in basis]   # rows
def solve_alpha(Npt):
    """alpha over basis vertices with sum alpha_j (1, v_j) = (1, N): solve Bm^T alpha = (1,N)"""
    n = D + 1
    M = [[Bm[j][r] for j in range(n)] + [([Fraction(1)] + Npt)[r]] for r in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0); M[c], M[p] = M[p], M[c]
        pv = M[c][c]; M[c] = [v / pv for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]; M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    a = np.zeros(NV, dtype=object); a[:] = Fraction(0)
    for j in range(n): a[basis[j]] = M[j][n]
    return a
def min_over_orbit(S, alpha):
    """min over g in G of sum_v alpha_v * (gS)_v, plus a witness (float scan, exact recheck)."""
    T = np.asarray(S, dtype=np.uint8).reshape(4, 4, 4, 4)
    al = np.array([float(t) for t in alpha]).reshape(4, 4, 4, 4)
    al3 = np.moveaxis(al, 3, 0).reshape(4, 64)
    best = (np.inf, None)
    for k, a in _cands(T):
        M = np.einsum('nis,js->nij', a.astype(float), al3)      # slice i of candidate placed at j
        for p3 in P4:
            v = M[:, p3, [0, 1, 2, 3]].sum(axis=1)
            n = int(np.argmin(v))
            if v[n] < best[0]: best = (float(v[n]), (k, n, tuple(p3)))
    return best
def exact_value(S, alpha, wit):
    k, n, p3 = wit
    T = np.asarray(S, dtype=np.int64).reshape(4, 4, 4, 4)
    U = np.transpose(T, AXP[k])[P4[I0[n]]][:, P4[I1[n]]][:, :, P4[I2[n]]]
    U = np.moveaxis(U, 3, 0)[list(p3)]          # slices placed at positions j
    U = np.moveaxis(U, 0, 3).ravel()
    return sum(Fraction(int(U[i])) * alpha[i] for i in range(NV)), U
if __name__ == '__main__':
    st = json.load(open('adm_state.json'))
    classes = sorted(st['classes'].values(), key=lambda c: c['orbit'])
    verts = read_ext(sys.argv[1])
    print('NS vertices read:', len(verts), flush=True)
    det = {tuple(Fraction(int(t)) for t in VCG[i]) for i in range(NV)}
    nonlocal_ = [v for v in verts if tuple(v) not in det]
    print('deterministic among them:', len(verts) - len(nonlocal_), 'nonlocal:', len(nonlocal_), flush=True)
    # reduce nonlocal vertices by the symmetry group acting on CG coords is not implemented; check all.
    report = []; allok = True
    for vi, Npt in enumerate(nonlocal_):
        alpha = solve_alpha(Npt)
        found = None
        for c in classes:
            if c['tight'] == 240: continue          # positivity is never violated by NS points
            val, wit = min_over_orbit(c['S'], alpha)
            if val < -1e-9:
                ex, U = exact_value(c['S'], alpha, wit)
                if ex < 0: found = (c['tight'], c['orbit'], str(ex)); break
        allok &= found is not None
        report.append(dict(vertex=vi, witness_class_tight=found and found[0], witness_class_orbit=found and found[1], exact_value=found and found[2]))
        if vi % 50 == 0 or found is None: print(vi, found, flush=True)
    json.dump(report, open('ns_check_report.json', 'w'))
    print('ALL NONLOCAL NS VERTICES VIOLATE A KNOWN FACET:', allok, 'count', len(nonlocal_))
