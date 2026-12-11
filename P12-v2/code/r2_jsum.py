"""R2: independent exact-rational evaluation of the sector kernel by the closed form
  X_N(|D_k><D_l|)_{ab} = [C(M,k)C(M,l)C(N,a)C(N,b)]^{-1/2} [t^{min(k,l)}] det(t)^p *
      sum_j N!/(j!(a-j)!(b-j)!(N-a-b+j)!) lam^{a+b-2j} t^{min(a,b)-j} (al+be t)^{N-a-b+j} (be+al t)^j
(explicit multinomials and binomial expansions, Fractions; no recursion) and comparison with the
float recursion kernel of symopt.Kernel.  The square-root normalisation is compared squared."""
import sys, numpy as np
from fractions import Fraction as F
from math import comb, factorial
from symopt import Kernel

def polymul(a, b, deg):
    out = [F(0)] * (deg + 1)
    for i, x in enumerate(a[: deg + 1]):
        if x:
            for j, y in enumerate(b[: deg + 1 - i]):
                out[i + j] += x * y
    return out

def binpoly(c0, c1, n, deg):  # (c0 + c1 t)^n
    return [comb(n, i) * c0 ** (n - i) * c1 ** i if i <= n else F(0) for i in range(deg + 1)]

def check(kind, q, M, K):
    q = F(q)
    r, s = (q * (1 - q), q * q) if kind == "bb84" else (q, F(0))
    al, be, lam = 1 - 2 * r, 2 * r, 1 - 2 * r - 2 * s
    c0, c1 = al * be, al * al + be * be - lam * lam
    kern = Kernel(M, float(r), float(s), K)
    worst = 0.0; count = 0
    for N, mult, Kn, Lidx in kern.sectors:
        p = (M - N) // 2
        # det^p by trinomial expansion
        dp = [F(0)] * (K + 1)
        for j1 in range(p + 1):
            for j2 in range(p - j1 + 1):
                m = j1 + 2 * j2
                if m <= K:
                    dp[m] += F(factorial(p), factorial(j1) * factorial(j2) * factorial(p - j1 - j2)) * c0 ** (p - j1) * c1 ** j1
        for a in range(min(N, K + 6) + 1):
            for b in range(min(N, K + 6) + 1):
                d = a - b
                G = [F(0)] * (K + 1)
                for j in range(max(0, a + b - N), min(a, b) + 1):
                    sh = min(a, b) - j
                    if sh > K: continue
                    mn = F(factorial(N), factorial(j) * factorial(a - j) * factorial(b - j) * factorial(N - a - b + j))
                    poly = polymul(binpoly(al, be, N - a - b + j, K), binpoly(be, al, j, K), K - sh)
                    for i, x in enumerate(poly):
                        G[i + sh] += mn * lam ** (a + b - 2 * j) * x
                H = polymul(dp, G, K)
                for k in range(K + 1):
                    l = k - d
                    if not (0 <= l <= K): continue
                    num = H[min(k, l)]
                    exact_sq = num * num / (comb(M, k) * comb(M, l) * comb(N, a) * comb(N, b))
                    val = Kn[a, b, k]
                    if exact_sq == 0:
                        assert abs(val) < 1e-300; continue
                    rel = abs(val * val / float(exact_sq) - 1)
                    worst = max(worst, rel); count += 1
    return worst, count

if __name__ == "__main__":
    for kind, q, M, K in [("bb84", "1/9", 13, 6), ("twopauli", "3/25", 20, 9), ("bb84", "61/500", 31, 12)]:
        w, c = check(kind, q, M, K)
        print(kind, q, M, K, "entries", c, "max rel err (squared)", w)
        assert w < 1e-11
    print("R2 j-sum check OK")
