"""Export the 34 facet-class representatives of L(2,2,4,4): slack vectors on the 256 deterministic
vertices and integer inequalities sum_k a_k q_k <= b in Collins-Gisin coordinates
q = (pA(a|x) a<3, pB(b|y) b<3, p(ab|xy) a,b<3)."""
import sys, os, json
from fractions import Fraction
from math import gcd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adm2244 import VCG, NV, D, strat
from ns_check import basis, Bm
st = json.load(open('adm_state.json'))
cgn = []
for x in range(2):
    for a in range(3): cgn.append(f'pA({a}|{x})')
for y in range(2):
    for b in range(3): cgn.append(f'pB({b}|{y})')
for x in range(2):
    for y in range(2):
        for a in range(3):
            for b in range(3): cgn.append(f'p({a}{b}|{x}{y})')
def functional(S):
    # s(v) = b - a.v : solve on affine basis rows (1, v): [1 v] . (b, -a) = s
    n = D + 1
    M = [[Bm[j][r] for r in range(n)] + [Fraction(S[basis[j]])] for j in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0); M[c], M[p] = M[p], M[c]
        pv = M[c][c]; M[c] = [v / pv for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]; M[r] = [u - f * w for u, w in zip(M[r], M[c])]
    sol = [M[r][n] for r in range(n)]
    b, a = sol[0], [-t for t in sol[1:]]
    den = 1
    for t in [b] + a: den = den * t.denominator // gcd(den, t.denominator)
    b, a = int(b * den), [int(t * den) for t in a]
    for i in range(NV):
        assert b - sum(a[k] * int(VCG[i][k]) for k in range(D)) == S[i] * den
    return b, a
out = []
for n_, (k, c) in enumerate(sorted(st['classes'].items(), key=lambda kv: (kv[1]['tight'] == 240, kv[1]['orbit'], kv[1]['tight']))):
    b, a = functional(c['S'])
    expr = ' '.join(f'{"+" if v > 0 else "-"}{abs(v) if abs(v) != 1 else ""}{cgn[i]}' for i, v in enumerate(a) if v)
    out.append(dict(index=n_ + 1, id=k[:10], tight_vertices=c['tight'], max_slack=c['maxslack'], stabilizer=c['stab'], orbit=c['orbit'],
                    inequality=f'{expr} <= {b}', cg_coeffs=a, rhs=b, slack_on_deterministic_vertices=c['S']))
json.dump(dict(scenario='(X,Y,A,B)=(2,2,4,4)', vertex_order='index = (a0*4+a1)*16 + (b0*4+b1), a_x = Alice output for setting x, b_y = Bob output for setting y',
               cg_coordinates=cgn, classes=out, total_facets=sum(o['orbit'] for o in out)), open('reps_2244.json', 'w'), indent=1)
print(len(out), sum(o['orbit'] for o in out))
for o in out[:3]: print(o['index'], o['orbit'], o['inequality'][:150])
