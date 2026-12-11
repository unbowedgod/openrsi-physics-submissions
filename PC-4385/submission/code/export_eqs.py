"""Write every safe mixed / triple-trace master equation (raw F^ST, F^DT form and normalised S, D form)."""
import sympy as sp
from master import all_equations, safe, sector
from normal import normalize, canonical_args
eqs = all_equations()
with open('equations.txt', 'w') as f:
    f.write('# Collinear-limit master equations, SO(N) colour structure by colour structure (safe ones only).\n'
            '# Variables: locus p6=p3, s123=s234=s345=0; x1=s23, x2=s34, x3=s56, x4=-x1-x2-x3.\n'
            '# Raw form: sum_T K_T [A4col A4col]_c with K_T*(2/eps); F^ST(s,t), F^DT(s,t) as in arXiv:2610.12318 Sec. 2.2 (label eq:single_double_tr)-(2.9).\n'
            '# Normalised form: S(s,t) = -s t F^ST/g2, D(s,t) = -s F^DT/k2 (numerator after clearing denominators).\n')
    n = 0
    for key in sorted(eqs, key=lambda k: (sector(k), k)):
        if sector(key) in ('MIX', 'TRIPLE') and safe(key) and sp.expand(eqs[key]) != 0:
            n += 1
            f.write(f'\n[{sector(key)}] colour {key}\n  raw:  {sp.expand(eqs[key])} = 0\n'
                    f'  norm: {sp.factor(canonical_args(sp.expand(sp.numer(normalize(eqs[key])))))} = 0\n')
    f.write(f'\n# {n} nonzero safe mixed/triple equations\n')
print('wrote equations.txt')
