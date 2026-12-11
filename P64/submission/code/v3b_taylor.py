"""V3b. Fully independent check at weak coupling: exact rational free moments (vertex elimination),
Taylor series of Z, <s_e>, <s_f>, <s_e s_f> in the couplings to order KMAX, for K_{2,3} at N=9
(case 'K_{2,3} weak coupling' of v3_cov.py). Sites: u=0, v=1, w1=2, w2=3, w3=4."""
from fractions import Fraction as Q
from math import factorial
import sys
from moments import moment
N = 9
E = {(0,2): Q(3,10), (1,2): Q(2,10), (0,3): Q(4,10), (1,3): Q(1,10), (0,4): Q(2,10), (1,4): Q(3,10)}
edges = list(E); e = (0,2); f = (1,3)
KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10
def mono_moment(counts, extra):
    es = []
    for ed, c in zip(edges, counts): es += [ed]*c
    es += extra
    return moment(N, tuple(sorted(es)))
def compositions(k, n):
    if n == 1: yield (k,); return
    for i in range(k+1):
        for rest in compositions(k-i, n-1): yield (i,)+rest
S = {"Z": Q(0), "e": Q(0), "f": Q(0), "ef": Q(0)}
for k in range(KMAX+1):
    for c in compositions(k, len(edges)):
        w = Q(1)
        for ed, ci in zip(edges, c): w *= E[ed]**ci / factorial(ci)
        S["Z"] += w*mono_moment(c, [])
        S["e"] += w*mono_moment(c, [e]); S["f"] += w*mono_moment(c, [f]); S["ef"] += w*mono_moment(c, [e, f])
cov = S["ef"]/S["Z"] - S["e"]*S["f"]/S["Z"]**2
print(f"order {KMAX}: Cov ~ {float(cov):.15e}")
