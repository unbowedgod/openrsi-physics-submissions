"""Numerical screen: g(t)=E[s_e | s_uv = t] for a pinned path u..v; is it nondecreasing in t?"""
import numpy as np
from scipy.special import iv, ivp, eval_gegenbauer, gammaln, comb
import itertools
def setup(N, Lmax):
    lam = N/2-1
    ell = np.arange(Lmax)
    d = (2*ell+N-2)/(N-2)*np.exp(gammaln(ell+N-2)-gammaln(ell+1)-gammaln(N-2))
    return lam, ell, d
def k(N, ell, J):   # k_l(J) up to the common factor Gamma(N/2)(2/J)^lam (cancels in ratios per edge), use exact form
    lam = N/2-1
    return np.exp(gammaln(N/2)+lam*np.log(2/J))*iv(ell+lam, J)
def kp(N, ell, J):
    lam=N/2-1
    c=np.exp(gammaln(N/2)+lam*np.log(2/J))
    return c*(ivp(ell+lam,J) - lam/J*iv(ell+lam,J))
def g(N, Js, e, ts, Lmax=80):
    lam, ell, d = setup(N, Lmax)
    C = np.array([eval_gegenbauer(l, lam, ts)/eval_gegenbauer(l, lam, 1.0) for l in ell])  # Lmax x T
    w = d.copy(); we = d.copy()
    for i,J in enumerate(Js):
        w = w*k(N,ell,J)
        we = we*(kp(N,ell,J) if i==e else k(N,ell,J))
    return (we@C)/(w@C)
ts = np.linspace(-0.999,0.999,801)
rng = np.random.default_rng(1)
bad=0; tot=0
for N in (3,4,5,8):
    for L in (2,3,4,5):
        for trial in range(40):
            Js = rng.choice([0.2,0.7,1.5,3.0,6.0], size=L)
            for e in range(L):
                y = g(N, Js, e, ts)
                dy = np.diff(y); tot+=1
                if dy.min() < -1e-9:
                    bad+=1
                    if bad<10: print("NONMONO",N,Js,e,dy.min(), ts[np.argmin(dy)])
print("total",tot,"nonmonotone",bad)
