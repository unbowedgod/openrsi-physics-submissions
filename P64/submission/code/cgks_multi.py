"""CGKS2 with one multi-body interaction row v (monomial in dot products) and gamma = k:
F = sum_{j=0..k} binom(k,j) [<a+b+j v><(k-j) v> - <a+j v><b+(k-j) v>]."""
import sys, itertools, time
from math import comb
from cgks_pair import M, vecs, add
def scale(v, j): return tuple(j*x for x in v)
def F(n, a, b, v, k):
    return sum(comb(k, j)*(M(n, add(a,b,scale(v,j)))*M(n, scale(v,k-j)) - M(n, add(a,scale(v,j)))*M(n, add(b,scale(v,k-j)))) for j in range(k+1))
if __name__ == "__main__":
    n, da, dv, K = map(int, sys.argv[1:5])
    t=time.time(); cnt=neg=0
    A=[x for x in vecs(da) if any(x)]; Vs=[x for x in vecs(dv) if sum(x)>=2]
    for i,a in enumerate(A):
        for b in A[i:]:
            for v in Vs:
                for k in range(1,K+1):
                    f=F(n,a,b,v,k); cnt+=1
                    if f<0:
                        neg+=1
                        if neg<=20: print("NEG",n,a,b,v,k,f,flush=True)
    print(f"n={n} |a|,|b|<={da} |v|<={dv} k<={K}: checked {cnt}, negative {neg}, {time.time()-t:.1f}s")
