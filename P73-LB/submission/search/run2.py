import sys, math, numpy as np
import split2 as S, blocklean as BLm
from fractions import Fraction as Fr
nsec, d, U, J = int(sys.argv[1]), int(sys.argv[2]), float(Fr(sys.argv[3])), sys.argv[4]
pmax = int(sys.argv[5]); dtot = int(sys.argv[6]); iters = int(sys.argv[7]); tdeg = int(sys.argv[8]) if len(sys.argv) > 8 else pmax
if J == 'zhao':
    knots = [U * x for x in (0, 1/36, 1/3, 2/3, 35/36, 1)]
elif J.startswith('g:'):
    knots = [U * float(Fr(x)) for x in J[2:].split(',')]
elif J.startswith('cheb'):
    JJ = int(J[4:]); knots = [U * (1 - math.cos(math.pi * i / JJ)) / 2 for i in range(JJ + 1)]
else:
    JJ = int(J); knots = [U * i / JJ for i in range(JJ + 1)]
B0 = S.words(d, nsec); B1 = S.words(d - 1, nsec)
span = S.prods(B0) | S.prods(B1, loc=True)
St = S.storages(span, nsec, dtot, pmax)
print('storages by p', {p: sum(1 for q, _ in St if q == p) for p in range(pmax + 1)}, 'basis0', sum(map(len, B0)), 'basis1', sum(map(len, B1)), flush=True)
A, r, c, Ball, f, cm, bm, pos, wid = S.build(nsec, knots, B0, B1, St, tdeg)
s = BLm.BL(A, r, c, Ball, f, cm, bm)
import os
eps = float(os.getenv('EPS', '0'))
if eps:
    s.c = s.c - eps * (s.mt @ s.pack([np.eye(len(b)) for b in Ball]))
    print('reserve eps', eps, flush=True)
print('measures', len(s.meas), 'max n_mu', max(me['c1'] - me['c0'] for me in s.meas), flush=True)
try:
    y = s.run(iters, log=lambda q: print(q, flush=True))
except np.linalg.LinAlgError as e:   # late-iteration breakdown: fall back to the best iterate kept so far
    if not hasattr(s, 'best'): raise
    _, bi, bo, s.x, s.w, s.Z, s.S = s.best
    print(f"stopped on {e}; best iterate {bi}: err {s.best[0]:.1e} dual {bo:.10f}", flush=True)
import pickle
out = sys.argv[9] if len(sys.argv) > 9 else None
if out:
    pickle.dump(dict(nsec=nsec, d=d, knots=knots, U=U, St=St, w=s.w, Z=s.Z, x=s.x, Ball=Ball, f=f, args=sys.argv), open(out, 'wb'))
    print('saved', out)
