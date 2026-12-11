"""L_2 facet orbits; exact max of each facet over the PPT_2 vertices; seesaw lower bound over EB_2."""
import json
from fractions import Fraction
import numpy as np
import cdd.gmp as cg
from pauli import labels
import eb2_in_L2 as E
from ppt2_in_L2 import eps_matrix, theta

LV, facets = E.facets_L()
reps = E.orbit_reps(facets)
n, N = 2, 16
Em, th = eps_matrix(n), theta(n)
rows = []
for P in range(N):
    for w in (np.ones(N, dtype=int), th):
        c = Em[P] * w
        rows.append([int(c[0])] + [int(v) for v in c[1:]])
gen = cg.copy_generators(cg.polyhedron_from_matrix(cg.matrix_from_array(rows, rep_type=cg.RepType.INEQUALITY)))
PV = [[Fraction(1)] + [Fraction(v) for v in r[1:]] for r in gen.array]
rng = np.random.default_rng(11)
out = []
for (g, h), size in reps:
    pptmax = max(sum(Fraction(gi) * vi for gi, vi in zip(g, v)) for v in PV)
    lb = E.seesaw(np.array(g, float), rng, starts=300)
    print(f'size {size:4d} h={h} PPT_2-max={pptmax} ({float(pptmax):.6f}) EB seesaw={lb:.9f}', {l: c for l, c in zip(labels(2), g) if c})
    out.append({'g': g, 'h': h, 'orbit_size': size, 'ppt_max': str(pptmax), 'seesaw': lb})
json.dump(out, open('facets_L2.json', 'w'), indent=1)
