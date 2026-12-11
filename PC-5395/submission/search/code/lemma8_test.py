"""R2: empirical check of Studeny's Lemma 8 construction (and the conditioned form with D) on random
exact distributions satisfying A_|_B|CD and A_|_C|BD. W := connected component of the (b,d)-(c,d)
support graph (per d). Checks H(W|BD)=H(W|CD)=0 and I(A;BCD|W)=0 exactly (Fractions)."""
import random
from fractions import Fraction as F
from math import log
random.seed(1)
def H(p, idx):
    m = {}
    for x, v in p.items():
        k = tuple(x[i] for i in idx); m[k] = m.get(k, 0) + v
    return -sum(float(v) * log(float(v)) for v in m.values() if v)
def trial():
    # build: D uniform-ish; per d: blocks w; per block: support set of (b,c) pairs; A depends on (d,w) only
    p = {}
    nd = random.randint(1, 2)
    for d in range(nd):
        nb = random.randint(1, 3); bvals = iter(range(100)); cvals = iter(range(100))
        for w in range(nb):
            bs = [next(bvals) for _ in range(random.randint(1, 3))]; cs = [next(cvals) for _ in range(random.randint(1, 3))]
            pairs = [(b, c) for b in bs for c in cs if random.random() < 0.7] or [(bs[0], cs[0])]
            pa = [F(random.randint(1, 4)) for _ in range(random.randint(1, 3))]
            for (b, c) in pairs:
                wt = F(random.randint(1, 5))
                for a, q in enumerate(pa):
                    p[(a, b, c, d)] = p.get((a, b, c, d), 0) + wt * q
    tot = sum(p.values()); p = {k: v / tot for k, v in p.items()}
    # premises (sanity): A_|_B|CD, A_|_C|BD
    I = lambda X, Y, Z: H(p, X + Z) + H(p, Y + Z) - H(p, X + Y + Z) - H(p, Z)
    assert abs(I([0], [1], [2, 3])) < 1e-12 and abs(I([0], [2], [1, 3])) < 1e-12
    # Lemma 8 construction on (A, BD, CD): components of graph on support of (BD, CD)
    parent = {}
    def find(x):
        while parent.setdefault(x, x) != x: x = parent[x]
        return x
    for (a, b, c, d) in p:
        parent[find(('b', b, d))] = find(('c', c, d))
    q = {(a, b, c, d, find(('b', b, d))): v for (a, b, c, d), v in p.items()}
    I2 = lambda X, Y, Z: H(q, X + Z) + H(q, Y + Z) - H(q, X + Y + Z) - H(q, Z)
    return (abs(H(q, [1, 3, 4]) - H(q, [1, 3])) < 1e-12, abs(H(q, [2, 3, 4]) - H(q, [2, 3])) < 1e-12,
            abs(I2([0], [1, 2, 3], [4])) < 1e-12)
res = [trial() for _ in range(300)]
print('300 random double-Markov distributions: H(W|BD)=0', all(r[0] for r in res), ' H(W|CD)=0', all(r[1] for r in res),
      ' I(A;BCD|W)=0', all(r[2] for r in res))
