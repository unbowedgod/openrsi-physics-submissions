"""Independent numerical Parke--Taylor / six-point BCFW residue evaluator.

Checks every DDM partial against BCJ insertion reconstruction before squaring.
No compiled SLP or Cartesian recursion is called from this module.
"""
from functools import reduce,lru_cache
from itertools import combinations
from operator import mul
import mpmath as mp
from finite_field import F2
from bcj import reconstruct
from colour import ddm_matrix,orderings

@lru_cache(None)
def gram(n):return [[int(x) for x in row] for row in ddm_matrix(n)]

def evaluate(inputs,n,mod):
    double=mod=="double"
    exact=mod is True
    Z=F2 if exact else complex if double else mp.mpc
    legs=tuple(range(n))
    def l(i,j):return Z(inputs[f'l{i}{j}r'],inputs[f'l{i}{j}i'])
    @lru_cache(None)
    def angle(i,j):return l(i,0)*l(j,1)-l(i,1)*l(j,0)
    def square(i,j):
        return angle(i,j).conjugate()*(-1 if (i<2)!=(j<2) else 1)
    def sij(i,j):return angle(i,j)*square(i,j)
    def conjugate(x):return x.conjugate()
    def norm(x):return x*conjugate(x)
    def fourth(x):
        y=x*x
        return y*y
    def check(a,b):
        diff=a-b
        if exact:assert diff.a==diff.b==0
        elif not double:assert abs(diff)<mp.mpf('1e-40')*max(1,abs(a),abs(b))
    orders=orderings(n)
    basis,expand=reconstruct(orders,sij)
    indices=[orders.index(v) for v in basis]
    C=gram(n)
    def colour(values):
        for x,y in zip(values,expand([values[i] for i in indices])):check(x,y)
        return sum(x*sum(y.conjugate()*k for y,k in zip(values,row) if k) for x,row in zip(values,C))

    pt=[1/reduce(mul,(angle(o[i-1],o[i]) for i in legs)) for o in orders]
    total=2*colour(pt)*sum(fourth(sij(i,j)) for i,j in combinations(legs,2))
    if n==6:
        @lru_cache(None)
        def minor(J,H):
            return sum(angle(H[(s+1)%3],H[(s+2)%3])*square(J[(t+1)%3],J[(t+2)%3])
                       for s,i in enumerate(H) for t,j in enumerate(J) if i==j)
        def triples(o):return [(o+o)[i:i+3] for i in legs]
        def cells(o):
            tri=triples(o)
            for i in (0,2,4):
                J=tri[(i+3)%6]
                yield J,1/reduce(mul,(minor(J,t) for k,t in enumerate(tri) if i!=k))
        residues=[list(cells(o)) for o in orders]
        sectors={}
        for H in combinations(legs,3):
            v=[sum(fourth(minor(J,H))*r for J,r in terms) for terms in residues]
            sectors[H]=colour(v)
        for H,q in sectors.items():check(q,sectors[tuple(i for i in legs if i not in H)])
        total+=sum(sectors.values())
    total*=2**(n-2)
    if exact:
        assert total.b==0
        return total.a
    return total.real

