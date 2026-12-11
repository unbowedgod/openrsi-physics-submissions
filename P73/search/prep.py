"""Build pulse.json for cert.py from an optsym solution x = [T, phi_0..phi_{N/2-1}, theta].
usage: python prep.py runs/sym.npy out.json [D=12] [rho=1e-9]"""
import sys, json
from fractions import Fraction
import numpy as np
from flint import ctx
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "verify"))
import cert

ctx.prec = 256
src, out = sys.argv[1], sys.argv[2]
D = int(sys.argv[3]) if len(sys.argv) > 3 else 12
rho = sys.argv[4] if len(sys.argv) > 4 else "1e-9"
x = np.load(src)
N = 2 * (len(x) - 2)
qi = [int(round(v * 10 ** D)) for v in x[1:N // 2 + 1]]
q = [Fraction(v, 10 ** D) for v in qi]
p = [Fraction(repr(float(x[0])))] + [Fraction(0)] * 4


def mid(v):
    return float(v.mid())


for it in range(8):  # Newton on exact points, float linear solve, rationalise step
    F, J, Z2, Z3, ex, _ = cert.F_and_J(N, q, [cert.R(v) for v in p])
    Fm = np.array([mid(v) for v in F]); Jm = np.array([[mid(v) for v in row] for row in J])
    print(it, "max|F|", np.max(np.abs(Fm)), "cond", np.linalg.cond(Jm), "J", mid(ex), flush=True)
    if np.max(np.abs(Fm)) < 1e-16:
        break
    step = np.linalg.solve(Jm, Fm)
    p = [pi - Fraction(f"{s:.25e}") for pi, s in zip(p, step)]

p = [Fraction(format(float(v), ".17e")) for v in p]   # exact short decimals (what pulse.json stores)
F, J, Z2, Z3, ex, _ = cert.F_and_J(N, q, [cert.R(v) for v in p])
Jm = np.array([[mid(v) for v in row] for row in J])
Q = np.linalg.inv(Jm)
json.dump({"N": N, "D": D, "q": [str(v) for v in qi], "p0": [format(float(v), ".17e") for v in p],
           "rho": rho, "Q": [[format(v, ".12e") for v in row] for row in Q]}, open(out, "w"), indent=0)
print("wrote", out)
