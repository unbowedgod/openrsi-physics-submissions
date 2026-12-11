"""Free the Gram matrices of the blocks touching negative residual monomials; keep other blocks' rank-one
squares fixed. Constraint: for each monomial mu,  Delta(mu) - Fixed(mu) - sum_free G-contributions >= 0."""
import pickle, sys, numpy as np, cvxpy as cp
from collections import defaultdict
from erickson import form_sc; from layers import delta_and_P
g = sys.argv[1]; extra = int(sys.argv[2]) if len(sys.argv) > 2 else 0
k, signs, R = pickle.load(open(f'out/{g}.flip.pkl', 'rb'))
k, a, sg = form_sc('g/' + g)
k, Dl, P = delta_and_P('g/' + g)
neg = {u for u, v in R.items() if v < 0}
info = {}
for sm in a:
    sh = sum(3**i for i in range(k) if sm >> i & 1)
    A = defaultdict(int)
    for cm, poly in a[sm].items():
        for u, v in poly.items(): A[u] += signs[(sm, cm)] * v
    bl = sorted(u for u in set().union(*[set(p) for p in a[sm].values()]))
    info[sm] = (sh, bl, A)
def touches(sm):
    sh, bl, A = info[sm]
    return any(sh + u + w in neg for i, u in enumerate(bl) for w in bl[i:])
free = [sm for sm in a if touches(sm)]
# optionally free more: blocks touching the monomials touched by free blocks (one more layer)
for _ in range(extra):
    mons = {info[sm][0] + u + w for sm in free for i, u in enumerate(info[sm][1]) for w in info[sm][1][i:]}
    free = [sm for sm in a if sm in free or any(info[sm][0] + u + w in mons for i, u in enumerate(info[sm][1]) for w in info[sm][1][i:])]
print('free blocks', len(free), 'sizes', sorted(len(info[s][1]) for s in free))
fixed = defaultdict(int)
for sm, (sh, bl, A) in info.items():
    if sm in free: continue
    it = [(u, v) for u, v in A.items() if v]
    for i, (u, s) in enumerate(it):
        fixed[sh + 2*u] += s*s
        for w, t in it[i+1:]: fixed[sh + u + w] += 2*s*t
Gs = {}; terms = defaultdict(list)
for sm in free:
    sh, bl, A = info[sm]; n = len(bl)
    G = cp.Variable((n, n), symmetric=True); Gs[sm] = G
    for i in range(n):
        for j in range(i, n):
            terms[sh + bl[i] + bl[j]].append((G, i, j, 1 if i == j else 2))
cons = [G >> 0 for G in Gs.values()]
slack = {}
for mu, lst in terms.items():
    budget = Dl.get(mu, 0) - fixed.get(mu, 0)
    expr = sum(f * G[i, j] for G, i, j, f in lst)
    cons.append(expr <= budget)
    slack[mu] = budget
print('monomial constraints', len(terms), 'zero-budget', sum(1 for b in slack.values() if b == 0), 'negative-budget', sum(1 for b in slack.values() if b < 0))
obj = cp.Minimize(sum(cp.trace(G) for G in Gs.values()))
prob = cp.Problem(obj, cons)
prob.solve(solver='CLARABEL', verbose=False)
print('status', prob.status, 'obj', prob.value)
if prob.status in ('optimal', 'optimal_inaccurate'):
    sol = {sm: Gs[sm].value for sm in free}
    pickle.dump((free, {sm: info[sm] for sm in free}, dict(fixed), sol), open(f'out/{g}.sdp.pkl', 'wb'))
    ev = [np.linalg.eigvalsh(v).min() for v in sol.values()]
    print('min eig per block', min(ev))
