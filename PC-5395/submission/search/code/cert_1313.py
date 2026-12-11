import json
from fractions import Fraction as Fr
from pm import *
from dmlp import build_rows
from ext import w_rows
from exact import certify, verify
R = load_rays(); h = vec_to_h(R[1313])
X = lambda *e: sum(1 << (i - 1) for i in e)
W1, W2 = 32, 64
inst1 = (X(1), X(2), X(3), X(5))           # X1 _|_ X2 | X3X5  and  X1 _|_ X3 | X2X5
m1, eq1 = build_rows(h, [inst1])          # m1 = 6, W1 = bit 5
assert m1 == 6
def Iform(A, B, C):
    d = {}
    for T, c in ((A | C, 1), (B | C, 1), (A | B | C, -1), (C, -1)):
        if T: d[T] = d.get(T, 0) + c
    return {T: c for T, c in d.items() if c}
prem2 = [Iform(X(4), X(2), X(5) | W1), Iform(X(4), X(5) | W1, X(2))]
out = {'inst1': list(inst1), 'premises2': [], 'inst2': None, 'infeasible': None}
for T in prem2:
    c = certify(m1, eq1, T); assert c and verify(m1, eq1, c, T)
    out['premises2'].append({'T': {str(k): v for k, v in T.items()}, 'y': {str(i): str(v) for i, v in c['y'].items()},
                             'z': {str(i): str(v) for i, v in c['z'].items()}})
    print('premise forced-zero certificate ok: #y', len(c['y']), '#z', len(c['z']))
inst2 = (X(4), X(2), X(5) | W1, 0)          # X4 _|_ X2 | X5W1  and  X4 _|_ X5W1 | X2
eq2 = eq1 + w_rows(inst2, 6)
c = certify(7, eq2); assert c and verify(7, eq2, c)
print('2-step infeasibility certificate ok: #y', len(c['y']), '#z', len(c['z']),
      'max denom', max(Fr(v).denominator for v in list(c['y'].values()) + list(c['z'].values())))
out['inst2'] = list(inst2)
out['infeasible'] = {'y': {str(i): str(v) for i, v in c['y'].items()}, 'z': {str(i): str(v) for i, v in c['z'].items()}}
json.dump(out, open('../cert_1313.json', 'w'), indent=1)
# readable
el7 = elemental(7); LB = '12345WV'
for i, v in c['y'].items():
    k = el7[i][0]
    print('  y', v, f"H({LB[k[1]]}|rest)" if k[0] == 'FD' else f"I({LB[k[1]]};{LB[k[2]]}|{name(k[3], LB)})")
for e, v in c['z'].items():
    d, r = eq2[e]; print('  z', v, {name(T, LB): cc for T, cc in d.items()}, '=', r)
