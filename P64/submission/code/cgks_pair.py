"""Exhaustive exact CGKS2 check (Abdesselam Conj. 1.1) on K4 with pair interactions V = edges.
F(a,b,g) = sum_{al+be=g} binom(g,al) [<a+b+al><be> - <a+al><b+be>]."""
import sys, itertools, time
from fractions import Fraction as Q
from math import comb, prod
from moments import moment
P = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def M(n, c):
    return moment(n, tuple(sorted(e for e, k in zip(P, c) for _ in range(k))))
def vecs(maxdeg, dim=6):
    for d in range(maxdeg+1):
        for comp in itertools.combinations_with_replacement(range(dim), d):
            v = [0]*dim
            for i in comp: v[i] += 1
            yield tuple(v)
def add(*vs): return tuple(map(sum, zip(*vs)))
def subs(g):
    for al in itertools.product(*[range(x+1) for x in g]):
        yield al, tuple(x-y for x, y in zip(g, al)), prod(comb(x, y) for x, y in zip(g, al))
def F(n, a, b, g):
    return sum(c*(M(n, add(a,b,al))*M(n, be) - M(n, add(a,al))*M(n, add(b,be))) for al, be, c in subs(g))
if __name__ == "__main__":
    n = int(sys.argv[1]); da, dg = int(sys.argv[2]), int(sys.argv[3])
    t = time.time(); cnt = neg = zero = 0; worst = None
    A = [v for v in vecs(da) if any(v)]
    G = list(vecs(dg))
    for i, a in enumerate(A):
        for b in A[i:]:
            for g in G:
                f = F(n, a, b, g); cnt += 1
                if f < 0:
                    neg += 1
                    if neg <= 20: print("NEG", n, a, b, g, f, flush=True)
                elif f == 0: zero += 1
    print(f"n={n} |a|,|b|<={da} |g|<={dg}: checked {cnt}, negative {neg}, zero {zero}, {time.time()-t:.1f}s")
