"""Expand F^ST=-1/(st) e^E, F^DT=-1/(s(1+B00 s)) e^E (hatted), E = sum_r 4^r B_{2r,2r}/(2r+1)(s^n+t^n+u^n),
read off a_{k,q}, b_{k,q} in 2610.12318 conventions, compare with its printed tables (Sec. 4.1, eq:SUSY_akq, eq:SUSY_bkq)."""
import sympy as sp
from orders import paper_tables
(B0, B2, B4, B6, B8), pa, pb = paper_tables()
s, t, w = sp.symbols('s t w')
u = -s - t
E = sp.expand(sum(4**r*Br/(2*r+1)*(s**(2*r+1) + t**(2*r+1) + u**(2*r+1)) for r, Br in [(1, B2), (2, B4), (3, B6), (4, B8)]))
def trunc(ex, d): return sum(cf*s**m[0]*t**m[1] for m, cf in sp.Poly(sp.expand(ex), s, t).terms() if sum(m) <= d)
E2 = trunc(E*E, 10); E3 = trunc(E2*E, 10)
eE = trunc(1 + E + E2/2 + E3/6, 10)                  # E^4 starts at degree 12
fST = sp.expand(sp.cancel((1 - eE)/(s*t)))             # = F^ST + 1/(st)
fDT = sp.expand(sp.cancel(trunc(1 - sum((-B0*s)**k for k in range(11))*eE, 10)/s))
PST = sp.Poly(fST, s, t); PDT = sp.Poly(sp.expand(fDT.subs(t, (w - s)/2)), s, w)   # t-u = w
bad = [('a', k, q) for (k, q), P in pa.items() if sp.expand(PST.coeff_monomial(s**(k-q)*t**q) - P) != 0]
bad += [('b', k, q) for (k, q), P in pb.items() if sp.expand(PDT.coeff_monomial(s**(k-q)*w**q) - P) != 0]
print('exponential family vs 2610.12318 tables: compared', len(pa) + len(pb), 'coefficients symbolically; mismatches:', bad)
