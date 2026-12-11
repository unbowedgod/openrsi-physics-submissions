"""Independent check (R2) of a list of facet-class representatives of L(2,2,A,A) (or general X,Y,A,B
with X=Y=2): parses PANDA-style inequalities, and for each:
 (1) validity on all deterministic vertices (exact integers),
 (2) facet: tight vertices span affine dimension = dim L (exact rank),
 (3) canonical form under the full relabelling group (party swap, setting swaps, outcome perms),
     to confirm the classes are pairwise inequivalent,
 (4) orbit size = |G| / |Stab| computed exactly; total facet count printed.
Usage: python -I verify_classes.py X Y A B ineqfile"""
import sys, re, itertools, math, json
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
from bellpoly import setup, rank_exact
X, Y, A, B = map(int, sys.argv[1:5]); fn = sys.argv[5]
coords, cidx, strat, sidx, V = setup(X, Y, A, B)
nA, nB = A ** X, B ** Y
names = {f"p{a}{b}_{x}{y}": cidx[(a, b, x, y)] for (a, b, x, y) in coords}
def parse(line):
    lhs, rhs = line.split('<=')
    c = np.zeros(len(coords), dtype=object)
    for m in re.finditer(r'([+-]?)(\d*)(p\d+_\d+)', lhs):
        s = -1 if m.group(1) == '-' else 1
        k = int(m.group(2)) if m.group(2) else 1
        c[names[m.group(3)]] += s * k
    return c, int(rhs)
ineqs = [parse(l) for l in open(fn) if '<=' in l]
# dimension of L: affine rank of vertices
Vl = [list(map(int, v)) for v in V]
dimL = rank_exact([[1] + v for v in Vl]) - 1
# group: Alice ops on fa-index, Bob ops on fb-index
def local_ops(M, K):
    strats = list(itertools.product(range(K), repeat=M)); si = {s: i for i, s in enumerate(strats)}
    ops = []
    for sx in itertools.permutations(range(M)):
        for sig in itertools.product(list(itertools.permutations(range(K))), repeat=M):
            ops.append([si[tuple(sig[x][s[sx[x]]] for x in range(M))] for s in strats])
    return np.array(ops)
PA, PB = local_ops(X, A), local_ops(Y, B)
swap = (X == Y and A == B)
G = len(PA) * len(PB) * (2 if swap else 1)
def slack(c, d):
    s = np.array([d - int(np.dot(c, v)) for v in V], dtype=object)
    g = 0
    for t in s: g = math.gcd(g, int(t))
    return np.array([int(t) // g for t in s], dtype=np.int64).reshape(nA, nB)
def canon_and_stab(S):
    best = None; stab = 0
    mats = [S] + ([S.T] if swap else [])
    for M in mats:
        for pa in PA:
            M1 = M[pa]                       # rows permuted
            # all column perms at once: shape (|PB|, nA, nB)
            C = M1[:, PB].transpose(1, 0, 2)
            stab += int(np.all(C == S, axis=(1, 2)).sum())
            flat = C.reshape(len(PB), -1)
            # lexicographic min row
            order = np.lexsort(flat.T[::-1])
            cand = flat[order[0]]
            if best is None or tuple(cand) < tuple(best): best = cand.copy()
    return tuple(best), stab
res = []; seen = {}; total = 0; ok = True
for k, (c, d) in enumerate(ineqs):
    S = slack(c, d)
    valid = bool((S >= 0).all())
    tight = [Vl[i] for i in range(len(Vl)) if S.flat[i] == 0]
    fdim = rank_exact([[1] + v for v in tight]) - 1 if tight else -1
    isfacet = valid and fdim == dimL - 1
    can, stab = canon_and_stab(S)
    orb = G // stab
    dup = seen.get(can)
    seen.setdefault(can, k)
    total += orb
    ok &= isfacet and dup is None and G % stab == 0
    res.append(dict(k=k + 1, valid=valid, tight=len(tight), facet=isfacet, stab=stab, orbit=orb, duplicate_of=dup, maxslack=int(S.max())))
    print(res[-1], flush=True)
print(json.dumps(dict(scenario=[X, Y, A, B], dimL=dimL, group_order=G, classes=len(ineqs), distinct=len(seen), total_facets=total, all_ok=bool(ok))))
