"""Independent exact fundamental-trace and adjoint-chain Gram matrices."""
import itertools
from fractions import Fraction as F
from functools import lru_cache
import numpy as np

def orderings(n, trace=False):
    if trace:
        return [(0,)+p for p in itertools.permutations(range(1,n))]
    return [(0,)+p+(n-1,) for p in itertools.permutations(range(1,n-1))]

@lru_cache(None)
def trace_entry(order):
    # Fierz expand each pair of generators into U(3) exchange minus singlet.
    n=len(order)
    value=F(0)
    for mask in range(1<<n):
        a=[i for i in range(n) if mask>>i&1]
        b=[i for i in reversed(order) if mask>>i&1]
        k=len(a)
        if k:
            succ=dict(zip(a,a[1:]+a[:1]))
            rev=dict(zip(b,b[1:]+b[:1]))
            remaining=set(a)
            loops=0
            while remaining:
                loops+=1
                i=next(iter(remaining))
                while i in remaining:
                    remaining.remove(i)
                    i=succ[rev[i]]
        else:
            loops=2
        value+=F(-1,3)**(n-k)*3**loops
    return value/2**n

def trace_matrix(n):
    orders=orderings(n,True)
    return [[trace_entry(tuple(a.index(i) for i in b)) for b in orders] for a in orders]

def ddm_matrix(n):
    # 2 f^{abc} = A + sqrt(3) B, in the ordinary Gell-Mann basis.
    A=np.zeros((8,8,8),dtype=np.int64)
    B=np.zeros_like(A)
    for i,j,k,v in [(1,2,3,2),(1,4,7,1),(1,5,6,-1),(2,4,6,1),
                    (2,5,7,1),(3,4,5,1),(3,6,7,-1),(4,5,8,1),(6,7,8,1)]:
        dest=B if k==8 else A
        for u,w,z in [(i,j,k),(j,k,i),(k,i,j)]:
            dest[u-1,w-1,z-1]=v
            dest[w-1,u-1,z-1]=-v
    e,o=A,B
    for _ in range(n-3):
        def join(x,y): return np.tensordot(x,y,axes=1)
        e,o=join(e,A)+3*join(o,B),join(o,A)+join(e,B)
    orders=orderings(n)
    def entry(p):
        u,v=e.transpose(np.argsort(p)),o.transpose(np.argsort(p))
        assert (e*v+o*u).sum()==0
        return F(int((e*u+3*o*v).sum()),4**(n-2))
    row={p:entry(p) for p in orders}
    return [[row[tuple(a.index(i) for i in b)] for b in orders] for a in orders]

