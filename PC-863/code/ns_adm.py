"""Vertex classes of NS(2,2,4,4) by symmetric adjacency decomposition on vertices (exact).
At a vertex N with zero set Z, the edge directions are the extreme rays of the tangent cone
{d : sum_ab d(ab|xy)=0, no-signalling, d_e >= 0 for e in Z}; each ray gives the adjacent vertex
by the ratio test. Neighbours are canonicalised with ns_canon. Since the vertex graph of a polytope is
connected, the orbit-closure is the full vertex set up to symmetry."""
import sys, os, json
from fractions import Fraction
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cdd.gmp as cdd
from ns_canon import canon_ns, to_matrix
X = Y = 2; A = B = 4
coords = [(a, b, x, y) for x in range(X) for y in range(Y) for a in range(A) for b in range(B)]
ci = {c: i for i, c in enumerate(coords)}; n = len(coords)
EQ = []
for x in range(X):
    for y in range(Y):
        EQ.append({ci[(a, b, x, y)]: 1 for a in range(A) for b in range(B)})
for x in range(X):
    for a in range(A):
        for y in range(1, Y):
            c = {ci[(a, b, x, y)]: 1 for b in range(B)}
            for b in range(B): c[ci[(a, b, x, 0)]] = c.get(ci[(a, b, x, 0)], 0) - 1
            EQ.append(c)
for y in range(Y):
    for b in range(B):
        for x in range(1, X):
            c = {ci[(a, b, x, y)]: 1 for a in range(A)}
            for a in range(A): c[ci[(a, b, 0, y)]] = c.get(ci[(a, b, 0, y)], 0) - 1
            EQ.append(c)
def edges(N):
    Z = [e for e in range(n) if N[e] == 0]
    rows = []; lin = []
    for c in EQ:
        lin.append(len(rows)); rows.append([0] + [c.get(i, 0) for i in range(n)])
    for e in Z:
        rows.append([0] + [1 if i == e else 0 for i in range(n)])
    mat = cdd.matrix_from_array(rows, lin_set=lin, rep_type=cdd.RepType.INEQUALITY)
    Gm = cdd.copy_generators(cdd.polyhedron_from_matrix(mat))
    assert len(Gm.lin_set) == 0, 'cone not pointed'
    out = []
    for r in Gm.array:
        r = [Fraction(t) for t in r]
        assert r[0] == 0
        d = r[1:]
        neg = [(N[e] / (-d[e])) for e in range(n) if d[e] < 0]
        assert neg, 'unbounded edge'
        t = min(neg)
        out.append([N[e] + t * d[e] for e in range(n)])
    return out, len(Z)
def key(N): return canon_ns(to_matrix([int(v * 12) for v in N]))
if __name__ == '__main__':
    start = [Fraction(1) if (a == 0 and b == 0) else Fraction(0) for (a, b, x, y) in coords]   # deterministic
    classes = {key(start): dict(N=start, done=False)}
    while True:
        todo = [k for k, c in classes.items() if not c['done']]
        if not todo: break
        k = todo[0]; c = classes[k]
        nb, nz = edges(c['N'])
        new = 0
        for M in nb:
            assert all(v >= 0 for v in M)
            for v in M: assert (v * 12).denominator == 1, 'denominator not dividing 12: extend canon scaling'
            kk = key(M)
            if kk not in classes: classes[kk] = dict(N=M, done=False); new += 1
        c['done'] = True; c['edges'] = len(nb); c['zeros'] = nz
        print('vertex class zeros=%d values=%s edges=%d new=%d | classes=%d' % (nz, sorted(set(str(v) for v in c['N'])), len(nb), new, len(classes)), flush=True)
    json.dump([dict(N=[str(v) for v in c['N']], zeros=c['zeros'], edges=c['edges']) for c in classes.values()], open('ns_vertex_classes.json', 'w'), indent=1)
    print('NS vertex classes:', len(classes))
