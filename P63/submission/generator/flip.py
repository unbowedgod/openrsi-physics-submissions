import pickle, sys, itertools
from collections import defaultdict
from layers import delta_and_P; from erickson import form_sc
g = sys.argv[1]
k, Dl, P = delta_and_P('g/' + g)
k, a, sg = form_sc('g/' + g)
def blockpoly(sm, signs):
    A = defaultdict(int)
    for cm, poly in a[sm].items():
        s = signs[(sm, cm)]
        for u, v in poly.items(): A[u] += s * v
    return {u: v for u, v in A.items() if v}
def sq(sm, A):
    sh = sum(3**i for i in range(k) if sm >> i & 1); out = defaultdict(int); it = list(A.items())
    for i, (u, s) in enumerate(it):
        out[sh + 2*u] += s*s
        for w, t in it[i+1:]: out[sh + u + w] += 2*s*t
    return out
signs = dict(sg)
blocks = {sm: sq(sm, blockpoly(sm, signs)) for sm in a}
R = defaultdict(int, Dl)
for sm, Q in blocks.items():
    for u, v in Q.items(): R[u] -= v
def negmass(R): return -sum(v for v in R.values() if v < 0)
cur = negmass(R); print('start neg mass', cur, 'neg terms', sum(v < 0 for v in R.values()))
it = 0
while cur > 0 and it < 50:
    it += 1
    negset = {u for u, v in R.items() if v < 0}
    best = None
    for sm in a:
        sh = sum(3**i for i in range(k) if sm >> i & 1)
        for cm in a[sm]:
            signs[(sm, cm)] *= -1
            Q2 = sq(sm, blockpoly(sm, signs))
            signs[(sm, cm)] *= -1
            Q1 = blocks[sm]
            # change in residual: R' = R + Q1 - Q2 on union of keys
            keys = set(Q1) | set(Q2)
            if not (keys & negset): continue
            d = 0
            for u in keys:
                r0 = R.get(u, 0); r1 = r0 + Q1.get(u, 0) - Q2.get(u, 0)
                d += max(0, -r1) - max(0, -r0)
            if best is None or d < best[0]: best = (d, sm, cm, Q2)
    if best is None or best[0] >= 0:
        print('no improving flip; best delta', None if best is None else best[0]); break
    d, sm, cm, Q2 = best
    for u in set(blocks[sm]) | set(Q2): R[u] += blocks[sm].get(u, 0) - Q2.get(u, 0)
    blocks[sm] = Q2; signs[(sm, cm)] *= -1; cur = negmass(R)
    print('flip', sm, cm, 'delta', d, '-> neg mass', cur, 'neg terms', sum(v < 0 for v in R.values()))
pickle.dump((k, signs, {u: v for u, v in R.items() if v}), open(f'out/{g}.flip.pkl', 'wb'))
print('final neg mass', cur, 'residual terms', sum(1 for v in R.values() if v), 'min', min(R.values()))
