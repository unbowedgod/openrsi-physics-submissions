"""Write a certificate spec: python mkspec.py out.json R beta c1,c2,.. [P1,P2,..|dtarget] [s0]
a_i from the LP (design.design); u = largest multiple of 1e-6 with 2*beta*u^2 < 1 (exact) minus 1e-6."""
import sys, json, math
from fractions import Fraction as F
from design import design
out, R, beta = sys.argv[1], int(sys.argv[2]), F(sys.argv[3])
cs = [x for x in sys.argv[4].split(',')]
arg5 = sys.argv[5] if len(sys.argv) > 5 else '2e-10'
s0 = sys.argv[6] if len(sys.argv) > 6 else '1/20000'
a, mis, A, P = design(R, [float(c) for c in cs], float(beta), float(arg5) if 'e' in arg5 else 2e-10)
if ',' in arg5: P = [int(x) for x in arg5.split(',')]
U = F(math.floor(1e6 / math.sqrt(2 * float(beta))), 10**6)
while 2 * beta * U * U >= 1: U -= F(1, 10**6)
U -= F(1, 10**6)
spec = dict(R=R, beta=str(beta), u=str(U), s0=s0, tails=[dict(c=c, a=repr(float(x)), P=int(p)) for c, x, p in zip(cs, a, P)])
json.dump(spec, open(out, 'w')); print(json.dumps(spec), 'missing~%.6f' % mis, 'A', [round(x, 3) for x in A])
