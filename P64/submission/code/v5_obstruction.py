"""V5. Obstruction (certified): for the O(3) path u - w - v with J_uw = 3, J_wv = 6, pinned at sigma_u . sigma_v = t,
g(t) = E[sigma_w . sigma_v | t] = R(|a|) (J1 t + J2)/|a|,  a = J1 sigma_u + J2 sigma_v,  R(x) = coth x - 1/x (Langevin),
and g'(-1) = 6 R'(3) - R(3) < 0.  So conditional bond energies across a 2-vertex separator need not be monotone in the
separator's dot product: the 'positive regression' route to GKS2 fails, although the covariance itself stays >= 0."""
import mpmath as mp
from mpmath import iv
iv.dps = 40
x = iv.mpf(3)
ex = iv.exp(x); emx = iv.exp(-x)
ch = (ex+emx)/2; sh = (ex-emx)/2
R = ch/sh - 1/x
Rp = 1/x**2 - 1/sh**2
d = 6*Rp - R
print("R(3)  in", R); print("R'(3) in", Rp); print("g'(-1) = 6R'(3) - R(3) in", d)
assert d.b < 0, "not certified"
# numeric cross-check by direct 2D quadrature of the vMF conditional law at t=-1 and t=-1+h
mp.mp.dps = 30
J1, J2 = mp.mpf(3), mp.mpf(6)
def g_closed(t):
    A = mp.sqrt(J1**2 + J2**2 + 2*J1*J2*t)
    return (mp.coth(A) - 1/A)*(J1*t + J2)/A
def g_quad(t):
    # sigma_v = e3, sigma_u = (sqrt(1-t^2),0,t); w = (sin th cos ph, sin th sin ph, cos th)
    su = (mp.sqrt(1-t*t), 0, t)
    wt = lambda th, ph: mp.e**(J1*(su[0]*mp.sin(th)*mp.cos(ph) + su[2]*mp.cos(th)) + J2*mp.cos(th))*mp.sin(th)
    num = mp.quad(lambda th, ph: wt(th, ph)*mp.cos(th), [0, mp.pi], [0, 2*mp.pi])
    den = mp.quad(lambda th, ph: wt(th, ph), [0, mp.pi], [0, 2*mp.pi])
    return num/den
for t in (mp.mpf(-1), mp.mpf(-0.99), mp.mpf(-0.9), mp.mpf(0), mp.mpf(1)):
    print("t =", mp.nstr(t, 4), " g closed =", mp.nstr(g_closed(t), 15), " g quad =", mp.nstr(g_quad(t), 15))
