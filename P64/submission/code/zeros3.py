"""Zeros of truncated path kernels K_L(t) = sum_l d_l prod_e k_l(J_e) C~_l(t) (monomial basis, high precision)."""
import mpmath as mp, sys
from tp2mp import kl, dl
mp.mp.dps=120
def cheb_mono(N,M):
    lam=mp.mpf(N)/2-1
    # C~_l as coefficient lists in t
    C=[[mp.mpf(1)],[mp.mpf(0),mp.mpf(1)]]
    for l in range(1,M-1):
        a=(l+2*lam)/(2*l+2*lam); b=l/(2*l+2*lam)
        tc=[mp.mpf(0)]+C[l]
        pc=C[l-1]+[mp.mpf(0)]*(len(tc)-len(C[l-1]))
        C.append([(x-b*y)/a for x,y in zip(tc,pc)])
    return C
def kernel_poly(N,Js,M):
    C=cheb_mono(N,M); p=[mp.mpf(0)]*M
    for l in range(M):
        c=dl(N,l)*mp.fprod(kl(N,l,J) for J in Js)
        for i,x in enumerate(C[l]): p[i]+=c*x
    return p
for N in (3,5,8):
    for Js in ([1,1,1],[3,3,3],[9,2,9],[5,5,5,5],[0.5,9,0.5],[2,2]):
        M=34
        p=kernel_poly(N,Js,M)
        r=mp.polyroots(p[::-1],maxsteps=400,extraprec=400)
        r=sorted(r,key=lambda z:abs(z))[:6]
        mx_im=max(abs(mp.im(z)) for z in r); mx_re=max(mp.re(z) for z in r)
        print(N,Js,"6 smallest roots: max|Im|",mp.nstr(mx_im,3),"max Re",mp.nstr(mx_re,6),[mp.nstr(z,6) for z in r[:3]])
