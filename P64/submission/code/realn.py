import sys, time
from fractions import Fraction as Q
from cgks_pair import F, vecs
da, dg = int(sys.argv[1]), int(sys.argv[2])
ns = [Q(k, 4) for k in range(1, 13)]  # 0.25 .. 3
A=[v for v in vecs(da) if any(v)]; G=list(vecs(dg))
t=time.time()
for n in ns:
    neg=0; worst=(0,None)
    for i,a in enumerate(A):
        for b in A[i:]:
            for g in G:
                f=F(n,a,b,g)
                if f<0:
                    neg+=1
                    if f<worst[0]: worst=(f,(a,b,g))
    print("n=",n,"negatives",neg,"worst",float(worst[0]),worst[1],flush=True)
print(time.time()-t)
