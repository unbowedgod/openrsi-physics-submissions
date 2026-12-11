"""R2 audit, step B: independent re-check of sampled leaves (pure Python + mpmath.iv, written separately from bb5).
For each leaf box it tries to prove 'no admissible solution in the box' with its own tests:
  gauge/ordering/translation/c_y>=0/radius constraints (c taken as the centre of mass interval, no gauge shortcut),
  containment in a verified symmetric Krawczyk box (kboxes_sym.npy),
  naive interval evaluation of the 16 CC equations, cluster sums and the cluster identity I_C = U_C + F_C,
and bisects (up to a budget) when one evaluation is not enough. Verdicts: confirmed / not_confirmed.
usage: python audit_check.py SAMPLE.npz OUT.json [max_leaves] [budget]
"""
import sys, json, numpy as np
from mpmath import iv, mpf
iv.prec = 64
RMAX = iv.mpf('2.4758202767527')
KB = np.load('kboxes_sym.npy')

def I(a, b):
    return iv.mpf([float(a), float(b)])

def pos(Z):
    return [(Z[k], iv.mpf(0)) for k in range(5)] + [(Z[5 + a], Z[8 + a]) for a in range(3)]

def contains0(x):
    return x.a <= 0 <= x.b

def no_solution(lo, hi):
    Z = [I(lo[k], hi[k]) for k in range(11)]
    # ordering x1<=..<=x5, u1<=u2<=u3
    for k in range(4):
        if lo[k] > hi[k + 1]: return 'order'
    for a in range(2):
        if lo[5 + a] > hi[6 + a]: return 'order'
    if (Z[0] + Z[4]).b < 0: return 'x-reflection'
    if not contains0(sum(Z[:8])): return 'translation'
    if sum(Z[8:11]).b < 0: return 'y-reflection'
    q = pos(Z)
    n = 8
    # radius |q_i - c| <= RMAX, c = centre of mass (computed without using the gauge)
    R2 = RMAX * RMAX
    for i in range(n):
        wx = q[i][0] * mpf(7) / 8 - sum((q[j][0] for j in range(n) if j != i), iv.mpf(0)) / 8
        wy = q[i][1] * mpf(7) / 8 - sum((q[j][1] for j in range(n) if j != i), iv.mpf(0)) / 8
        if (wx ** 2 + wy ** 2).a > R2.b: return 'radius'
    # verified symmetric Krawczyk boxes
    for kb in KB:
        if np.all(lo >= kb[:, 0]) and np.all(hi <= kb[:, 1]): return 'krawczyk'
    # pair terms
    T = {}; coll = set()
    for i in range(n):
        for j in range(n):
            if i == j: continue
            dx = q[j][0] - q[i][0]; dy = q[j][1] - q[i][1]
            if contains0(dx) and contains0(dy):
                coll.add((i, j)); continue
            r2 = dx ** 2 + dy ** 2
            r3 = r2 * iv.sqrt(r2)
            T[i, j] = (dx / r3, dy / r3)
    lab = list(range(n))
    for _ in range(n):
        for (i, j) in coll:
            m = min(lab[i], lab[j]); lab[i] = m; lab[j] = m
    for root in set(lab):
        C = [i for i in range(n) if lab[i] == root]
        fx = iv.mpf(0); fy = iv.mpf(0)
        for i in C:
            for j in range(n):
                if j in C: continue
                fx += T[i, j][0]; fy += T[i, j][1]
            fx += q[i][0] * mpf(7) / 8 - sum((q[j][0] for j in range(n) if j != i), iv.mpf(0)) / 8
            fy += q[i][1] * mpf(7) / 8 - sum((q[j][1] for j in range(n) if j != i), iv.mpf(0)) / 8
        if not contains0(fx) or not contains0(fy):
            return 'equation' if len(C) == 1 else 'cluster-sum'
        if len(C) > 1:
            Ic = iv.mpf(0); Uc = iv.mpf(0); Fc = iv.mpf(0)
            for i in C:
                wx = q[i][0] * mpf(7) / 8 - sum((q[j][0] for j in range(n) if j != i), iv.mpf(0)) / 8
                wy = q[i][1] * mpf(7) / 8 - sum((q[j][1] for j in range(n) if j != i), iv.mpf(0)) / 8
                Ic += wx ** 2 + wy ** 2
                for j in range(n):
                    if j == i: continue
                    if j in C:
                        if j > i:
                            dx = q[j][0] - q[i][0]; dy = q[j][1] - q[i][1]
                            rr = iv.sqrt(dx ** 2 + dy ** 2)
                            if rr.b > 0: Uc += 1 / iv.mpf(rr.b)    # lower bound of 1/r
                    else:
                        Fc -= T[i, j][0] * wx + T[i, j][1] * wy
            if (Uc.a + Fc.a) > Ic.b: return 'cluster-energy'
    return None

def prove(lo, hi, budget):
    stack = [(np.array(lo, float), np.array(hi, float))]; used = 0; why = {}
    while stack:
        lo, hi = stack.pop(); used += 1
        if used > budget: return False, used, why
        r = no_solution(lo, hi)
        if r is not None:
            why[r] = why.get(r, 0) + 1; continue
        k = int(np.argmax(hi - lo)); m = 0.5 * (lo[k] + hi[k])
        h1 = hi.copy(); h1[k] = m; l2 = lo.copy(); l2[k] = m
        stack += [(lo, h1), (l2, hi)]
    return True, used, why

if __name__ == '__main__':
    d = np.load(sys.argv[1]); out = sys.argv[2]
    maxl = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 9
    budget = int(sys.argv[4]) if len(sys.argv) > 4 else 512
    L = d['leaves'][:maxl]; Cd = d['codes'][:maxl]
    res = []; nconf = 0
    for t, (b, c) in enumerate(zip(L, Cd)):
        ok, used, why = prove(b[:, 0], b[:, 1], budget)
        nconf += ok
        res.append({'leaf': t, 'prod_code': int(c), 'confirmed': bool(ok), 'subboxes': used, 'why': why})
        if t % 50 == 0: print(t, 'confirmed so far', nconf, flush=True)
    json.dump({'n': len(res), 'confirmed': nconf, 'results': res}, open(out, 'w'), indent=0)
    print('leaves', len(res), 'confirmed', nconf, 'not confirmed', len(res) - nconf)
