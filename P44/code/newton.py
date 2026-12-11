import sys, math, numpy as np, json
from model import F, load_txt
# usage: newton.py ref.txt M T_target nbasis out.json
ref, M, T, nb, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
T0, phi0 = load_txt(ref)
n0 = len(phi0)
t0 = (np.arange(n0)+0.5)/n0; t = (np.arange(M)+0.5)/M
phi = np.interp(t, t0, np.unwrap(phi0))
# smooth basis: Legendre polynomials in x=2t-1
x = 2*t-1
Bas = np.polynomial.legendre.legvander(x, nb-1).T  # nb x M
c = np.zeros(nb)
def G(c): return F(phi + c @ Bas, T)[0]
r = G(c); print('initial |F|', np.abs(r).max(), flush=True)
for it in range(30):
    J = np.empty((11, nb)); h = 1e-7
    for i in range(nb):
        d = np.zeros(nb); d[i] = h
        J[:, i] = (G(c+d) - G(c-d))/(2*h)
    step = -np.linalg.lstsq(J, r, rcond=None)[0]
    lam = 1.0
    while lam > 1e-4:
        rn = G(c+lam*step)
        if np.abs(rn).max() < np.abs(r).max(): break
        lam /= 2
    c = c + lam*step; r = rn
    sv = np.linalg.svd(J, compute_uv=False)
    print(it, 'lam', lam, '|F|', np.abs(r).max(), 'svmin', sv.min(), flush=True)
    if np.abs(r).max() < 1e-14: break
_, hs = F(phi + c @ Bas, T)
print('h1', hs[0], 'h2', hs[1], 'Re(h2 conj(h1)^2)', (hs[1]*np.conj(hs[0])**2).real)
json.dump({'T': T, 'M': M, 'nb': nb, 'phi': list(phi + c @ Bas)}, open(out, 'w'))
