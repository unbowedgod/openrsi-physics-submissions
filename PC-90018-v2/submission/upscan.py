"""Float scan (no proof burden) of the order-side seed margin of Douglas-Mghirbi Prop. B.upper as a function of K,
using the exact end-segment cost f(nu) and re-choosing eps at its required value. Other constants as in the record."""
import math, sys, numpy as np
g=17/20; g0=91/100; kmin=4096; nmin=100; Dd=121; r=7/5; A0=3268; Rstar=56; N=497156; d=88; m0=1500; TILES=16
def margin(K, use_direct=True, epsfac=1+1e-9, N=N, d=d):
    s=2*K*g*g; assert s>1
    F=2*(g*(6-4*g)+5/kmin)/(g*(1-4/nmin)-1/(kmin*nmin))
    req=4*F**s*(Dd-1)**(1-s)/(s-1); eps=req*epsfac
    w=r+1/A0; inv=(1/(w*w)-eps)/2
    if inv<=0: return -99,None
    thr=math.log(inv/(A0*A0))
    m=math.ceil((1-g0)*N/2)
    l=np.array([0.0]+[1/rr**2-1/(d+1)**2 for rr in range(1,d+1)]); cum=np.cumsum(l)
    count=d*(d+1); A=np.repeat(np.arange(1,d+1),d+1); B=np.tile(np.arange(0,d+1),d)
    idx=lambda a,b:(a-1)*(d+1)+b
    ns=idx(np.minimum(d,A+1),B); nf=idx(1,A)
    ws=np.exp(-2*K*(cum[np.minimum(d,A+B)]-cum[A])); wf=np.exp(-2*K*cum[A])
    v=np.ones(count); logs=0.0
    for it in range(m0):
        v=ws*v[ns]+wf*v[nf]; mx=v.max(); v/=mx; logs+=math.log(mx)
    mv=ws*v[ns]+wf*v[nf]; lamp=(mv/v).max()
    logZl=logs+math.log(v[idx(1,0)])+(N-1-m0)*math.log(lamp)
    tail=lambda j: math.pi**2/6-sum(1/i**2 for i in range(1,j+1))
    ww=[math.exp(-2*K*2*(sum(1/i for i in range(1,j+1))+j*tail(j))) for j in range(1,TILES+1)]
    Ht=1+sum(ww); lamm=1+sum(x/Ht**j for j,x in enumerate(ww,1))
    logZJ=(N-TILES)*math.log(lamm)
    if use_direct:
        rr=np.arange(1,N); c=np.minimum(m,N-rr)-np.maximum(1,m+1-rr)+1; c=np.maximum(c,0)
        Cs=float((c/np.maximum(rr,d+1)**2.0).sum())
    else:
        Cs=math.log((m+1)/(d+1))+d/(2*(d+1))+m/(m+1)-m/(N-m+1)
    seed=math.log(2)-2*K*Cs+logZl-logZJ
    return thr-seed, dict(s=s,eps=eps,thr=thr,seed=seed,Cs=Cs)
for K in [11544/7225]+[float(x) for x in sys.argv[1:]]:
    print(K, 1/K, 'formula', margin(K,False)[0], 'direct', margin(K,True)[0])
