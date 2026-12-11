"""(i) Is the integer witness a facet of L_3? (rank of tight vertices)
(ii) Does the obstruction channel N_lambda (lambda from cert_n3.json) still map all inputs into STAB_3? (numerical)
(iii) max over EB_3 of the witness (seesaw), for comparison with the L_3 bound 7."""
import json, sys
import numpy as np
from fractions import Fraction as F
import exact_core as E
sys.argv = ['x', '3', '1', '0']
import n3_search as m

c = json.load(open('cert_n3.json'))
gi = c['g_integer_form']['coefficients']; bound = c['g_integer_form']['bound']
LAB = E.labels(3)
Lch = E.lagrangian_characters(3)
T = np.array([[1] + [chi.get(P, 0) for P in LAB[1:]] for chi in Lch
              if sum(gi.get(P, 0) * chi.get(P, 0) for P in LAB[1:]) == bound], float)
print('(i) tight L_3 vertices:', len(T), ' affine rank:', np.linalg.matrix_rank(T), '(63 = facet: the tight set lies on a hyperplane off the origin; exact check in n3_facet_rank.py)')
va = [complex(float(F(re)), float(F(im))) for re, im in c['state_a']]
vb = [complex(float(F(re)), float(F(im))) for re, im in c['state_b']]
va = np.array(va) / np.linalg.norm(va); vb = np.array(vb) / np.linalg.norm(vb)
lam = m.pv(va) * m.pv(vb)
rng = np.random.default_rng(3)
best = 0
for r in range(300):
    cc = m.rand_pure(8, rng)
    for it in range(30):
        val, g = m.gauge(m.S, lam * m.pv(cc))
        cc = m.top(np.einsum('k,kij->ij', g * lam, m.PSarr))
    best = max(best, m.gauge(m.S, lam * m.pv(cc))[0])
print(f'(ii) obstruction channel: max over 300 seesaw inputs of gauge_STAB(lambda∘c) = {best:.6f}  (<1 means output in STAB_3)')
gv = np.array([gi.get(P, 0) for P in LAB], float)
best3 = max(m.improve([m.rand_pure(8, rng), m.rand_pure(8, rng)], gv, sweeps=60) and 0 for _ in range(1)) if False else None
vals = []
for r in range(200):
    s = m.improve([m.rand_pure(8, rng), m.rand_pure(8, rng)], gv, sweeps=60)
    vals.append(float(gv @ (m.pv(s[0]) * m.pv(s[1]))))
print(f'(iii) witness max over EB_3 (seesaw, 200 starts) = {max(vals):.8f}   vs L_3 bound {bound}')
