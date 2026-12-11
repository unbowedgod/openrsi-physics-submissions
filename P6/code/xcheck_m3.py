import os, sys, random, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from m3scan import load_magma, code_generators, accumulate, wht, TSTAR
from choi import m3_state_generators, choi_polys, choi_to_code, t_axis
from stab import code_polys
random.seed(1)
base = os.environ.get('P6_DB', 'data/munemasa/')
maxerr = 0
for L in [8, 10, 12]:
    codes = load_magma(os.path.join(base, f'{L}.magma'))
    for trial in range(6):
        ci = random.randrange(len(codes)); N, rows = codes[ci]
        j = random.randrange(N); n = N - 1
        K = random.randrange(1 << n)
        gx, gz = code_generators(rows, N)
        h0 = np.zeros(1 << n); h1 = np.zeros(1 << n)
        accumulate(gx, gz, N, j, TSTAR, h0, h1); wht(h0); wht(h1)
        fast = abs(h1[K]) / h0[K] / TSTAR
        G = m3_state_generators(rows, N)
        inputs = [i for i in range(N) if i != j]
        corners = {}
        for b, i in enumerate(inputs):
            e = -1 if (K >> b) & 1 else 1
            corners[i] = (e, e, e)
        P = choi_polys(G, j, corners)
        ev = lambda c, t: sum(ci_ * t ** k for k, ci_ in enumerate(c))
        D = ev(P['I'], TSTAR); X = ev(P['X'], TSTAR); Y = ev(P['Y'], TSTAR); Z = ev(P['Z'], TSTAR)
        exact = (abs(X) + abs(Y) + abs(Z)) / (3 * D) / TSTAR
        # also through the converted code with all inputs at (1,1,1)
        code = choi_to_code(G, j, corners)
        nn, WI, WX, WY, WZ = code_polys(code)
        D2 = ev(WI, TSTAR); r2 = (abs(ev(WX, TSTAR)) + abs(ev(WY, TSTAR)) + abs(ev(WZ, TSTAR))) / (3 * D2) / TSTAR
        print(L, ci, j, bin(K), 'fast %.12f exact %.12f viacode %.12f  XYZ %.6f %.6f %.6f' % (fast, exact, r2, X / D, Y / D, Z / D))
        maxerr = max(maxerr, abs(fast - exact), abs(exact - r2))
print('maxerr', maxerr)
