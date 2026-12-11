"""Two independent checkers for spherical codes in R^3.

exact: points read as exact binary fractions; max cosine^2 over positive-dot pairs computed in
       Fraction arithmetic (dot^2 / (|x|^2 |y|^2)), sqrt taken in mpmath at 60 digits.
mp:    every pair, mpmath at 50 digits, points normalised in mpmath.
Usage: python check.py file.json|file.txt [N ...]
"""
import json, sys
from fractions import Fraction
import numpy as np
import mpmath


def load(path):
    if path.endswith('.json'):
        return {int(k): np.array(v, dtype=float) for k, v in json.load(open(path)).items()}
    pts = [list(map(float, l.replace(',', ' ').split())) for l in open(path) if l.strip()]
    return {len(pts): np.array(pts)}


def max_cos_exact(P):
    P = np.asarray(P, float)
    U = P / np.linalg.norm(P, axis=1, keepdims=True)
    G = U @ U.T
    np.fill_diagonal(G, -2)
    cand = np.argwhere(np.triu(G >= G.max() - 1e-7, 1))  # float prefilter, margin >> float error
    F = [[Fraction(x) for x in p] for p in P]
    nn = [sum(c * c for c in p) for p in F]
    best, arg = Fraction(-1), None
    for i, j in cand:
        d = sum(a * b for a, b in zip(F[i], F[j]))
        if d <= 0:
            continue
        q = d * d / (nn[i] * nn[j])
        if q > best:
            best, arg = q, (int(i), int(j))
    mpmath.mp.dps = 60
    c = mpmath.sqrt(mpmath.mpf(best.numerator) / best.denominator)
    return c, arg, len(cand)


def max_cos_mp(P):
    mpmath.mp.dps = 50
    V = []
    for p in P:
        v = [mpmath.mpf(float(x)) for x in p]
        n = mpmath.sqrt(sum(x * x for x in v))
        V.append([x / n for x in v])
    best = mpmath.mpf(-2)
    for i in range(len(V)):
        a = V[i]
        for j in range(i + 1, len(V)):
            b = V[j]
            d = a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
            if d > best:
                best = d
    return best


if __name__ == '__main__':
    data = load(sys.argv[1])
    want = [int(x) for x in sys.argv[2:]] or sorted(data)
    for n in want:
        P = data[n]
        assert P.shape == (n, 3), P.shape
        ce, arg, nc = max_cos_exact(P)
        cm = max_cos_mp(P)
        mpmath.mp.dps = 50
        assert abs(ce - cm) < mpmath.mpf(10) ** -40, (ce, cm)
        ang = mpmath.acos(ce)
        print(f"N={n} maxcos={mpmath.nstr(ce, 20)} angle_rad={mpmath.nstr(ang, 20)} "
              f"angle_deg={mpmath.nstr(ang * 180 / mpmath.pi, 16)} pair={arg} near={nc}")
