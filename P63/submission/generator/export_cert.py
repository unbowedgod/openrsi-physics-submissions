"""Export certificate: Delta = sum_S x^S (sum_u w_{S,u} x^u)^2 + R, R >= 0 coefficientwise.
Blocks not freed: w = Erickson/Wagner signs after the recorded flip (integers). Freed blocks: exact rank-one
factor w of the rounded Gram matrix (G = w w^T)."""
import pickle, json, sys
from fractions import Fraction as Fr
from collections import defaultdict
from erickson import form_sc; from layers import read
g = sys.argv[1]
n, E, e, f = read('g/' + g)
others = [i for i in range(len(E)) if i not in (e, f)]; k = len(others)
k2, signs, _ = pickle.load(open(f'out/{g}.flip.pkl', 'rb'))
free, info, exactG, R = pickle.load(open(f'out/{g}.exact.pkl', 'rb'))
k3, a, sg = form_sc('g/' + g)
def edges_of(code):
    out = []
    for i in range(k):
        t = code % 3; code //= 3
        out += [others[i]] * t
    return out
def edges_of_mask(sm): return [others[i] for i in range(k) if sm >> i & 1]
blocks = []
for sm in sorted(a):
    if sm in free:
        sh, bl, A = info[sm]; M = exactG[sm]; nb = len(bl)
        p = max(range(nb), key=lambda i: M[i][i]); piv = M[p][p]
        # w_i = M[i][p] / sqrt(piv); piv must be a rational square
        from math import isqrt
        num, den = piv.numerator, piv.denominator
        assert isqrt(num)**2 == num and isqrt(den)**2 == den
        sq = Fr(isqrt(num), isqrt(den))
        w = {bl[i]: M[i][p] / sq for i in range(nb) if M[i][p] != 0}
    else:
        w = defaultdict(int)
        for cm, poly in a[sm].items():
            for u, v in poly.items(): w[u] += signs[(sm, cm)] * v
        w = {u: Fr(v) for u, v in w.items() if v}
    blocks.append({'S': edges_of_mask(sm), 'terms': [[edges_of(u), str(v)] for u, v in sorted(w.items())]})
cert = {'problem': 'OpenRSI-Physics Problem 63 (arboreal gas edge covariance)',
        'graph': {'n': n, 'edges': [list(x) for x in E]}, 'marked': [e, f],
        'statement': 'Delta(x) = B*C - A*D over unmarked edges equals sum_S x^S (sum_u w_{S,u} x^u)^2 + R(x) with R having nonnegative coefficients',
        'blocks': blocks}
json.dump(cert, open(f'out/{g}.cert.json', 'w'))
print('blocks', len(blocks), 'free', len(free), 'terms', sum(len(b['terms']) for b in blocks),
      'nonint weights', sum(1 for b in blocks for t in b['terms'] if Fr(t[1]).denominator != 1))
