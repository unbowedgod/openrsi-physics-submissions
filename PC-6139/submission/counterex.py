"""Rigorous counterexamples to Bétermin's Conjecture 1.3 (arXiv:2104.09795): for these s there is a unit-area
lattice L (shape z) with F_s(L) < F_s(A2). Also: at s >= 16 the triangular lattice is a strict local MAXIMUM
direction-wise (Hessian of F_s at rho negative definite), so not even a local minimizer."""
import cert4
from flint import arb
import math
rows = []
for s, x in [(14.9, 0.3531), (15.0, 0.3383), (16.0, 0.26), (18.0, 0.18), (20.0, 0.12), (24.0, 0.06), (30.0, 0.02)]:
    y = math.sqrt(1 - x * x)          # a lattice on the unit arc |z| = 1 (rhombic); any z works for a counterexample
    P, g, H = cert4.center_full(x, y, s / 2)
    rows.append((s, x, y, P.str(8), bool(P < 0)))
    print('s=%g z=%.4f+%.6fi  F_s(z)-F_s(A2) = %s  negative: %s' % (s, x, y, P.str(8), P < 0))
# square lattice
for s in [16.0, 20.0, 30.0]:
    P, g, H = cert4.center_full(0.0, 1.0, s / 2)
    print('s=%g square  F_s(Z2)-F_s(A2) = %s negative: %s' % (s, P.str(8), P < 0))
print('Hessian of F_s at rho (xx, xy, yy):')
for s in [14.0, 15.0, 15.8, 16.0, 18.0, 20.0, 30.0]:
    P, g, H = cert4.center_full(0.5, math.sqrt(3) / 2, s / 2)
    print('s=%g  hxx=%s hxy=%s hyy=%s' % (s, H[0].str(6), H[1].str(4), H[2].str(6)))
