"""High-precision screen: B_{l,l'} = int C~_l C~_l' G dmu_N, G = product of path kernels. All 2x2 minors >= 0 ?"""
import mpmath as mp, sys, itertools, random
mp.mp.dps = 70
def gegen_table(N, M, t):
    lam = mp.mpf(N)/2-1
    # normalized C~_l(t) via three-term recurrence: t C~_l = a_l C~_{l+1} + b_l C~_{l-1}, a_l=(l+2lam)/(2l+2lam), b_l=l/(2l+2lam)
    C=[mp.mpf(1), t]
    for l in range(1,M-1):
        a=(l+2*lam)/(2*l+2*lam); b=l/(2*l+2*lam)
        C.append((t*C[l]-b*C[l-1])/a)
    return C[:M]
def kl(N,l,J):
    J=mp.mpf(J); lam=mp.mpf(N)/2-1
    return mp.gamma(mp.mpf(N)/2)*(J/2)**l/mp.gamma(l+mp.mpf(N)/2)*mp.hyp0f1(l+mp.mpf(N)/2, J*J/4)
def dl(N,l):
    if l==0: return mp.mpf(1)
    return mp.mpf(2*l+N-2)/(N-2)*mp.binomial(l+N-3,l)
def path_kernel_fn(N, Js, Lmax=120):
    if len(Js)==1:
        J=mp.mpf(Js[0]); return lambda t: mp.e**(J*t)
    if len(Js)==2:
        A=mp.mpf(Js[0])**2+mp.mpf(Js[1])**2; B=2*mp.mpf(Js[0])*Js[1]
        return lambda t: mp.hyp0f1(mp.mpf(N)/2,(A+B*t)/4)
    coef=[dl(N,l)*mp.fprod(kl(N,l,J) for J in Js) for l in range(Lmax)]
    return lambda t: mp.fsum(c*Cv for c,Cv in zip(coef, gegen_table(N,Lmax,t)))
_glc={}
def gl_nodes(Q):
    if Q not in _glc:
        xs=[]
        for k in range(1,Q+1):
            x=mp.cos(mp.pi*(k-mp.mpf(1)/4)/(Q+mp.mpf(1)/2))
            for it in range(100):
                p0,p1=mp.mpf(1),x
                for n in range(2,Q+1): p0,p1=p1,((2*n-1)*x*p1-(n-1)*p0)/n
                dp=Q*(x*p1-p0)/(x*x-1)
                dx=p1/dp; x-=dx
                if abs(dx)<mp.mpf(10)**(-mp.mp.dps+5): break
            p0,p1=mp.mpf(1),x
            for n in range(2,Q+1): p0,p1=p1,((2*n-1)*x*p1-(n-1)*p0)/n
            dp=Q*(x*p1-p0)/(x*x-1)
            xs.append((x,2/((1-x*x)*dp*dp)))
        _glc[Q]=xs
    return _glc[Q]
def Bmat(N, kernels, M=9, Q=90):
    B=[[mp.mpf(0)]*M for _ in range(M)]
    tot=mp.mpf(0)
    if N%2==1:
        nodes=gl_nodes(Q)
    else:
        nodes=[(mp.cos(mp.pi*(k+mp.mpf(1)/2)/Q), None) for k in range(Q)]
    for t,wl in nodes:
        w=(wl*(1-t*t)**((N-3)//2)) if N%2==1 else (1-t*t)**(mp.mpf(N-2)/2)
        G=mp.fprod(K(t) for K in kernels)
        C=gegen_table(N,M,t)
        for i in range(M):
            for j in range(i,M):
                B[i][j]+=w*G*C[i]*C[j]
        tot+=w
    for i in range(M):
        for j in range(i): B[i][j]=B[j][i]
    return B
def worst_minor(B):
    M=len(B); worst=mp.inf; arg=None
    for i,j in itertools.combinations(range(M),2):
        for k,l in itertools.combinations(range(M),2):
            m=B[i][k]*B[j][l]-B[i][l]*B[j][k]
            sc=abs(B[i][k]*B[j][l])+abs(B[i][l]*B[j][k])
            r=m/sc
            if r<worst: worst=r; arg=(i,j,k,l)
    return worst,arg
if __name__=="__main__":
    random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 0)
    for N in (3,5,8):
        for L in (1,2,3,4):
            res=[]
            for tr in range(4):
                Js=[random.choice([0.3,1.0,2.5,5.0,9.0]) for _ in range(L)]
                w,a=worst_minor(Bmat(N,[path_kernel_fn(N,Js)]))
                res.append((w,Js,a))
            res.sort(key=lambda r:r[0])
            print(N,L,"worst rel 2x2 minor",mp.nstr(res[0][0],5),res[0][1],res[0][2],flush=True)
