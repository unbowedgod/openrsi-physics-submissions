"""Certificate builder by OUTER iteration (monotone, nested => invariant).
D-cones: C_0 = whole simplex, C_{n+1} = hull(F(C_n) u {ones}); cavity: I_0 = [0, VMAX], I_{n+1} = [min, max] of images.
Float vertices are exact dyadic rationals and are written exactly (Fraction(float)).
usage: python build_cert2.py q params.json out.json nD nP"""
import json, sys
from fractions import Fraction as Fr
import numpy as np
import cone
from cone import Model, fresh_patterns, contract, sign, opp, ONES, _cav
from kern2 import Kernel2

q = Fr(sys.argv[1]); P = json.load(open(sys.argv[2])); out = sys.argv[3]
nD = int(sys.argv[4]); nP = int(sys.argv[5])
PUSH = float(sys.argv[6]) if len(sys.argv) > 6 else 1e-12
kf = Kernel2(**{k: float(Fr(v)) for k, v in P.items()})
m = Model(1 - float(q), kf)
qf, pf = float(q), 1 - float(q)


def hull0(vs):
    return cone.hull(vs, tol=0.0)


SIMPLEX = [np.array([0, 1.0, 0, 0]), np.array([0, 0, 1.0, 0]), np.array([0, 0, 0, 1.0])]
D = {(a, k): list(SIMPLEX) for a in range(4) for k in ('maj', 'min')}
for it in range(nD):
    new = {}
    for (a, k) in D:
        vecs = [ONES.copy()]
        for F in fresh_patterns(a, k):
            for y, Tn in m.tensors(a, F).items():
                gl = []
                for dd, yy in zip(F, y):
                    ck = 'maj' if sign(dd) == sign(a) else 'min'
                    gl.append(np.array(D[(dd, ck)]) if yy else ONES[None, :].copy())
                vecs.extend(list(contract(Tn, gl)))
        new[(a, k)] = hull0(vecs)
    D = new


def cav_vec(v):
    return np.array([0, qf, qf * v, pf])


VMAX = 10.0
I = {k: (0.0, VMAX) for k in ('maj', 'min')}
for it in range(nP):
    new = {}
    for k in ('maj', 'min'):
        vs = []
        a = 0
        for a_c in range(4):
            if a == opp(a_c) or ('maj' if sign(a) == sign(a_c) else 'min') != k:
                continue
            for kc in ('rc', 'maj', 'min'):
                if kc == 'rc':
                    Pl = [cav_vec(1.0)]
                else:
                    Pl = [cav_vec(I[kc][0]), cav_vec(I[kc][1])]
                # orient parent cavity for a_c
                if sign(a_c) == -1:
                    Pl = [v[[0, 2, 1, 3]] for v in Pl]
                for vb in _cav(m, D, Pl, a_c, 'maj' if kc == 'rc' else kc, a, False):
                    vs.append(vb[2] / vb[1])
        new[k] = (min(vs), max(vs))
    I = new
    print('cavity', it, I, flush=True)

cones = {}
for kind in ('maj', 'min'):
    g = np.array([v[1:] / v[1:].sum() for v in D[(0, kind)]])
    c = g.mean(0)
    g = np.clip(c + (g - c) * (1 + PUSH), 0, None)
    cones[kind] = [[str(Fr(float(x))) for x in row] for row in g]
cav = {k: [str(Fr(I[k][0] * (1 - 1e-10))), str(Fr(I[k][1] * (1 + 1e-10)))] for k in I}
full = {k: str(Fr(v)) for k, v in P.items()}
for k in ('d10', 'd11', 'dl10', 'dl11', 'e10', 'e11', 'dw'):
    full.setdefault(k, '0')
for k in ('w', 'h', 'wb', 'hb', 'w0', 'h0'):
    full.setdefault(k, '1')
json.dump({'q': str(q), 'kernel': full, 'cavity': cav, 'cones': cones}, open(out, 'w'), indent=1)
print('wrote', out, {k: len(v) for k, v in cones.items()}, I)
