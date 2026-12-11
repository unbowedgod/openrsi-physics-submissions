"""Linearised mixed+triple (and optionally single-trace) system: kernel dimension at each degree n."""
import sys, sympy as sp
from master import *
from normal import S, D, normalize
eps = sp.Symbol('eps')
s_, t_ = sp.symbols('s t')

def unique_eqs(sectors):
    eqs, seen = all_equations(), []
    for key in sorted(eqs, key=lambda k: (sector(k), k)):
        if sector(key) in sectors and safe(key) and eqs[key] != 0:
            num = sp.expand(sp.numer(normalize(eqs[key])) / (g2 if sector(key) != 'TRIPLE' else 1) / (k2 if sector(key) != 'ST' else 1) / (k2 if sector(key) == 'TRIPLE' else 1))
            if not any(sp.expand(num - o) == 0 or sp.expand(num + o) == 0 for o in seen):
                seen.append(num)
    return seen

def basis(n):
    """monomial bases: S_n = s t P(s,t), P symmetric deg n-2; D_n = sum_{q even<n} s^{n-q} (s+2t)^q."""
    Sb = []
    if n >= 2:
        for i in range(0, (n - 2)//2 + 1):
            j = n - 2 - i
            Sb.append(s_*t_*(s_**i*t_**j + (s_**j*t_**i if i != j else 0)))
    Db = [s_**(n-q)*(s_+2*t_)**q for q in range(0, n, 2)] if n >= 1 else []
    return Sb, Db

def linear_system(eqs, n):
    Sb, Db = basis(n)
    cs = sp.symbols('cS0:%d' % len(Sb)); cd = sp.symbols('cD0:%d' % len(Db))
    Sn = sum(c*b for c, b in zip(cs, Sb)); Dn = sum(c*b for c, b in zip(cd, Db))
    Sf = sp.Lambda((s_, t_), 1 + eps*Sn); Df = sp.Lambda((s_, t_), 1 + eps*Dn)
    rows = []
    for e in eqs:
        lin = sp.expand(e.replace(S, Sf).replace(D, Df)).coeff(eps, 1)
        P = sp.Poly(lin, x1, x2, x3)
        for c in P.coeffs():
            rows.append([c.coeff(v) for v in cs + cd])
    M = sp.Matrix(rows) if rows else sp.zeros(0, len(cs)+len(cd))
    return M, cs + cd

if __name__ == '__main__':
    secs = sys.argv[1].split(',')
    N = int(sys.argv[2])
    eqs = unique_eqs(secs)
    print('sectors', secs, 'unique equations:', len(eqs))
    for n in range(1, N+1):
        M, v = linear_system(eqs, n)
        r = M.rank()
        ker = M.nullspace()
        print(n, 'unknowns', len(v), 'rank', r, 'kernel', len(v) - r, [list(k.T) for k in ker] if len(v)-r <= 2 else '')
        sys.stdout.flush()
