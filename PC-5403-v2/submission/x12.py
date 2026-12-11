"""Exact optimal vertex of the base program (all coords, by mask) -> x12.json"""
import sys, json, time, certify
from fractions import Fraction as Fr
prog = sys.argv[1]; t = time.time()
P, nr, m, ineq, eqs, rows, c, rstat, cstat, val, xf = certify.lp_basis([prog])
rhs = [0] * (len(rows) - 1) + [1]
x = certify.exact_primal(nr, rows, rhs, rstat, cstat)
out = {}
for (b, mask), col in P['cols'].items():
    out[mask] = str(x[m[col]])
ing = sum(int(v) * x[m[k]] for k, v in enumerate(certify.copylp.ing_vec(P['ncol'])) if v)
print('val', val, 'exact -Ing', -ing, float(-ing), '%.0fs' % (time.time() - t))
json.dump(dict(program=prog, value=str(-ing), x=out), open(sys.argv[2], 'w'))
