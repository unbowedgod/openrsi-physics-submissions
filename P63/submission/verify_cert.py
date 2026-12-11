"""Standalone verifier (no shared code with the generator). Python standard library only.

Checks, for the certificate JSON:
 (1) Delta := B*C - A*D, computed by brute force over all subsets of the unmarked edges, where for forests F
     of G - {e,f}: A = all, B = F+e forest, C = F+f forest, D = F+e+f forest;
 (2) Delta - sum_S x^S (sum_u w_{S,u} x^u)^2 has only nonnegative coefficients, and some positive one;
 (3) at random positive rational activities on ALL edges, the exact covariance numerator
     Z*Z_ef - Z_e*Z_f (full forest sums over all 2^m subsets) equals -y_e*y_f*Delta(x) and is < 0.
Consequence of (1)-(2): Delta > 0 on the open positive orthant, so Cov(1_e, 1_f) < 0 for all positive
activities.  usage: python3 verify_cert.py cert.json [n_random_points]"""
import json, sys, random
from fractions import Fraction
from collections import defaultdict


def is_forest(n, edges):
    p = list(range(n))
    def r(a):
        while p[a] != a:
            p[a] = p[p[a]]; a = p[a]
        return a
    for u, v in edges:
        a, b = r(u), r(v)
        if a == b:
            return False
        p[a] = b
    return True


def main(path, npts=5):
    C = json.load(open(path))
    n = C['graph']['n']; E = [tuple(x) for x in C['graph']['edges']]; e, f = C['marked']
    U = [i for i in range(len(E)) if i not in (e, f)]
    m = len(E)
    A, B, Cc, D = [], [], [], []
    for mask in range(1 << len(U)):
        F = [U[i] for i in range(len(U)) if mask >> i & 1]
        Fe = [E[g] for g in F]
        if not is_forest(n, Fe):
            continue
        key = tuple(1 if g in F else 0 for g in range(m))
        A.append(key)
        fe = is_forest(n, Fe + [E[e]]); ff = is_forest(n, Fe + [E[f]])
        if fe: B.append(key)
        if ff: Cc.append(key)
        if fe and ff and is_forest(n, Fe + [E[e], E[f]]): D.append(key)
    delta = defaultdict(int)
    add = lambda s, t: tuple(x + y for x, y in zip(s, t))
    for s in B:
        for t in Cc: delta[add(s, t)] += 1
    for s in A:
        for t in D: delta[add(s, t)] -= 1
    delta = {k: v for k, v in delta.items() if v}
    print('forest classes A,B,C,D =', len(A), len(B), len(Cc), len(D), '| Delta terms', len(delta),
          '| negative coefficients in Delta', sum(1 for v in delta.values() if v < 0))
    # (2) expand the certificate
    sos = defaultdict(Fraction)
    for blk in C['blocks']:
        S = [0] * m
        for g in blk['S']: S[g] += 1
        terms = []
        for edges_u, w in blk['terms']:
            u = [0] * m
            for g in edges_u: u[g] += 1
            assert u[e] == 0 and u[f] == 0
            terms.append((tuple(u), Fraction(w)))
        for i, (u, wu) in enumerate(terms):
            for j, (v, wv) in enumerate(terms):
                key = tuple(S[g] + u[g] + v[g] for g in range(m))
                sos[key] += wu * wv
    keys = set(delta) | set(sos)
    R = {kk: delta.get(kk, 0) - sos.get(kk, 0) for kk in keys}
    neg = [kk for kk, v in R.items() if v < 0]
    posn = sum(1 for v in R.values() if v > 0)
    print('certificate blocks', len(C['blocks']), '| residual: negative', len(neg), 'positive', posn,
          'zero', sum(1 for v in R.values() if v == 0))
    ok = not neg and posn > 0
    # (3) random exact covariance checks on the full graph
    rng = random.Random(20261210)
    for t in range(npts):
        y = [Fraction(rng.randint(1, 60), rng.randint(1, 60)) for _ in range(m)]
        Z = Ze = Zf = Zef = Fraction(0)
        for mask in range(1 << m):
            S = [g for g in range(m) if mask >> g & 1]
            if not is_forest(n, [E[g] for g in S]):
                continue
            w = Fraction(1)
            for g in S: w *= y[g]
            Z += w
            if mask >> e & 1: Ze += w
            if mask >> f & 1: Zf += w
            if mask >> e & 1 and mask >> f & 1: Zef += w
        num = Z * Zef - Ze * Zf
        dval = Fraction(0)
        for kk, v in delta.items():
            term = Fraction(v)
            for g in range(m):
                if kk[g]: term *= y[g] ** kk[g]
            dval += term
        same = (num == -y[e] * y[f] * dval)
        print(f'  random point {t}: cov numerator < 0: {num < 0}; equals -y_e y_f Delta(x): {same}')
        ok = ok and same and num < 0
    print('VERIFIED' if ok else 'NOT VERIFIED')
    return ok


if __name__ == '__main__':
    sys.exit(0 if main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 5) else 1)
