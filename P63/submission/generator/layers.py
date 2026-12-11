"""Python reference: forests of G-e-f, Delta as dict, tree 2-forest polynomial P, and helpers."""
import itertools, numpy as np
from collections import defaultdict
def read(path):
    t = open(path).read().split(); n, m = int(t[0]), int(t[1])
    E = [(int(t[2+2*i]), int(t[3+2*i])) for i in range(m)]
    e, f = int(t[2+2*m]), int(t[3+2*m]); return n, E, e, f
class DSU:
    def __init__(s, n): s.p = list(range(n))
    def find(s, a):
        while s.p[a] != a: a = s.p[a]
        return a
    def union(s, a, b):
        a, b = s.find(a), s.find(b)
        if a == b: return False
        s.p[a] = b; return True
def forests(n, ed):
    """yield (mask, dsu) for all forests by recursion"""
    out = []
    def rec(i, mask, parent):
        if i == len(ed):
            out.append((mask, parent[:])); return
        rec(i+1, mask, parent)
        p = parent[:]
        def find(a):
            while p[a] != a: a = p[a]
            return a
        a, b = find(ed[i][0]), find(ed[i][1])
        if a != b:
            p[a] = b; rec(i+1, mask | (1 << i), p)
    rec(0, 0, list(range(n)))
    return out
def code(mask, k, mult=1):
    return sum(3**g for g in range(k) if mask >> g & 1) * mult
def setup(path):
    n, E, e, f = read(path)
    ed = [E[i] for i in range(len(E)) if i not in (e, f)]
    return n, ed, E[e], E[f]
def delta_and_P(path):
    n, ed, (a, b), (c, d) = setup(path); k = len(ed)
    A, B, C, D = [], [], [], []
    P = defaultdict(int)
    def find(p, x):
        while p[x] != x: x = p[x]
        return x
    for mask, p in forests(n, ed):
        cm = code(mask, k)
        ra, rb, rc, rd = (find(p, v) for v in (a, b, c, d))
        A.append(cm)
        be, bf = ra != rb, rc != rd
        if be: B.append(cm)
        if bf: C.append(cm)
        if be and bf:
            # F+e+f forest?  after joining a-b, are c,d separate?
            def same_after(x, y):
                x, y = (ra if x in (ra, rb) else x), (ra if y in (ra, rb) else y)
                return x == y
            if not same_after(rc, rd): D.append(cm)
            ncomp = len({find(p, v) for v in range(n)})
            if ncomp == 2 and bin(mask).count('1') == n - 2:
                P[cm] += 1 if ra == rc else -1
    Dl = defaultdict(int)
    for x in B:
        for y in C: Dl[x+y] += 1
    for x in A:
        for y in D: Dl[x+y] -= 1
    return k, {u: v for u, v in Dl.items() if v}, dict(P)
def square(P):
    S = defaultdict(int); it = list(P.items())
    for i, (u, s) in enumerate(it):
        S[2*u] += s*s
        for v, t in it[i+1:]: S[u+v] += 2*s*t
    return S
def twoforest_P_by_T(path, maxT=1):
    """For each forest T of G-e-f with |T| <= maxT: Q_T = sum over spanning 2-forests F of G-e-f with F >= T,
    separating both e and f, sigma(F) x^(F-T).  Returns dict T(mask) -> {code: coef}."""
    n, ed, (a, b), (c, d) = setup(path); k = len(ed)
    def find(p, x):
        while p[x] != x: x = p[x]
        return x
    twof = []
    for mask, p in forests(n, ed):
        if bin(mask).count('1') != n - 2: continue
        ra, rb, rc, rd = (find(p, v) for v in (a, b, c, d))
        if ra != rb and rc != rd:
            twof.append((mask, 1 if ra == rc else -1))
    out = defaultdict(lambda: defaultdict(int))
    for mask, s in twof:
        bits = [g for g in range(k) if mask >> g & 1]
        for r in range(maxT + 1):
            for T in itertools.combinations(bits, r):
                tm = sum(1 << g for g in T)
                out[tm][code(mask & ~tm, k)] += s
    return k, out
