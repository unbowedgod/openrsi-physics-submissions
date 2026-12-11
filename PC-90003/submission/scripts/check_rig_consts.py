"""Exact check that the constant enclosures of rig.py / bnb2.py contain the true constants.
Imports the released rig.py by path. Usage: python -I check_rig_consts.py <release_src_dir>"""
import sys, math
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.prec = 400
sys.path.insert(0, sys.argv[1])
import numpy as np, rig
def contains(lo, hi, x): return mp.mpf(float(lo)) <= x <= mp.mpf(float(hi))
pi = mp.pi
out = []
out.append(('PIO2 contains pi/2', contains(rig.PIO2.lo, rig.PIO2.hi, pi / 2)))
out.append(('PI contains pi', contains(rig.PI.lo, rig.PI.hi, pi)))
PI7 = rig.PI * (1.0 / 7.0); P7I = rig.PI * (2.0 / 7.0)
out.append(('PI7 contains pi/7', contains(PI7.lo, PI7.hi, pi / 7)))
out.append(('P7I contains 2pi/7', contains(P7I.lo, P7I.hi, 2 * pi / 7)))
ul = 0.9009688679024191
out.append(('U_ contains cos(pi/7)', contains(np.nextafter(ul, -np.inf), np.nextafter(ul, np.inf), mp.cos(pi / 7))))
for k in range(12):
    c = (-1) ** k / rig._FACT[2 * k + 1]
    ex = mp.mpf((-1) ** k) / mp.factorial(2 * k + 1)
    out.append((f'sin coef k={k}', contains(rig.dn(c), rig.up(c), ex)))
    c = (-1) ** k / rig._FACT[2 * k]
    ex = mp.mpf((-1) ** k) / mp.factorial(2 * k)
    out.append((f'cos coef k={k}', contains(rig.dn(c), rig.up(c), ex)))
for k in range(14):
    c = (-1) ** k / (2 * k + 1)
    out.append((f'atan coef k={k}', contains(rig.dn(c), rig.up(c), mp.mpf((-1) ** k) / (2 * k + 1))))
# _FACT accuracy
worst = max(abs(mp.mpf(rig._FACT[k]) / mp.factorial(k) - 1) for k in range(40))
bad = [o for o in out if not o[1]]
for o in out: print(o[0], 'OK' if o[1] else 'FAIL')
print('max relative error of float factorial table:', mp.nstr(worst, 5))
print('FAILURES:', len(bad))
