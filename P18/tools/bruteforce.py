"""R2 cross-check against the real process on Z^2 (independent of the cone abstractions).
Simulates the breadth-first exploration with the certificate's kernel on actual lattice geometry; at every
expansion with at most NMAX assigned nonroot vertices, computes the posterior of the expanded vertex b by brute-force
enumeration of all assigned column states (likelihood = prod prior * prod kernel factors), and checks
  (1) P11/P01 = p/q and v = P10/P01 (oriented) lies in the certified cavity interval of b's kind
      (or v = 1 for root children),
  (2) domination of b's batch law over Bernoulli(q) on all up-sets.
usage: python bruteforce.py certificate.json runs seed"""
import json, sys, random, itertools
from fractions import Fraction as Fr
import numpy as np
import check_exact as ce

C = json.load(open(sys.argv[1])); runs = int(sys.argv[2]); random.seed(int(sys.argv[3]))
q = float(Fr(C['q'])); p = 1 - q
K = ce.Kern(C['kernel'])
V = {k: (float(Fr(C['cavity'][k][0])), float(Fr(C['cavity'][k][1]))) for k in ('maj', 'min')}
pi = np.array([q * q, q * p, p * q, p * p])
NMAX = int(sys.argv[4]) if len(sys.argv) > 4 else 8
PS = float(sys.argv[5]) if len(sys.argv) > 5 else p
PIS = [(1-PS)**2, (1-PS)*PS, PS*(1-PS), PS*PS]
DIRS = ce.DIRS


def kern_law(a, s, F, t):
    if a is None:
        return [(tuple(ce.nat(s, d, x) for (d, _), x in zip(F, t)), 1.0)]
    return [(y, float(pr)) for y, pr in K.law(a, s, F, t)]


def sample(law):
    r = random.random(); acc = 0
    for y, pr in law:
        acc += pr
        if r < acc:
            return y
    return law[-1][0]


def upsets(n):
    return ce_ups[n]


ce_ups = {}
for n in (1, 2, 3, 4):
    pts = list(itertools.product((0, 1), repeat=n)); res = []
    if n <= 3:
        for mask in range(1, (1 << len(pts)) - 1):
            S = {pts[i] for i in range(len(pts)) if mask >> i & 1}
            if all(tuple(max(x, z) for x, z in zip(u, w)) in S for u in S for w in pts):
                res.append(S)
    ce_ups[n] = res

worst = {'dom': 1e9, 'cav': 1e9}
nchecks = 0
for run in range(runs):
    state = {(0, 0): 3}       # hidden states (sampled lazily)
    parent, arrival, kind, depth = {(0, 0): None}, {(0, 0): None}, {(0, 0): 'root'}, {(0, 0): 0}
    pub = {(0, 0): 1}
    batches = []              # (parent, a, F(list of (d,role)), children list, y)
    order = [(0, 0)]          # queue of published-1 vertices, BFS by insertion
    expanded = set()
    qi = 0
    while qi < len(order):
        x = order[qi]; qi += 1
        a = arrival[x]
        sl = [(d, None) for d in range(4)] if a is None else ce.roles(a)
        F = [(d, r) for d, r in sl if (x[0] + DIRS[d][0], x[1] + DIRS[d][1]) not in pub]
        if not F:
            continue
        nonroot = [v for v in pub if v != (0, 0)]
        if x != (0, 0) and len(nonroot) <= NMAX:
            # ---- brute-force posterior of x ----
            verts = nonroot
            idx = {v: i for i, v in enumerate(verts)}
            n = len(verts)
            S = np.array(list(itertools.product(range(4), repeat=n)), dtype=np.int8) if n else np.zeros((1, 0), np.int8)
            w = np.prod(pi[S], axis=1) if n else np.ones(1)
            for (c, ac, Fc, ch, yc) in batches:
                sc = S[:, idx[c]] if c != (0, 0) else np.full(len(S), 3)
                cols = [S[:, idx[v]] for v in ch]
                table = {}
                key = sc.astype(np.int64)
                for col in cols:
                    key = key * 4 + col
                lik = np.zeros(4 ** (1 + len(ch)))
                for s in (0, 1, 2, 3):
                    for t in itertools.product(range(4), repeat=len(ch)):
                        val = sum(pr for y, pr in kern_law(ac, s, Fc, t) if y == yc)
                        k_ = s
                        for tt in t:
                            k_ = k_ * 4 + tt
                        lik[k_] = val
                w = w * lik[key]
            sx = S[:, idx[x]]
            post = np.array([w[sx == s].sum() for s in range(4)])
            o = post if ce.sgn(a) == 1 else post[[0, 2, 1, 3]]
            assert o[0] < 1e-300 * max(1, w.sum()) or o[0] == 0
            assert abs(o[3] * q - o[1] * p) <= 1e-9 * o[1], ('ratio', o)
            v = o[2] / o[1]
            if kind[x] == 'rc':
                gap = -abs(v - 1)
                assert abs(v - 1) < 1e-9, ('rc v', v)
            else:
                lo, hi = V[kind[x]]
                gap = min(v - lo, hi - v)
                assert gap > -1e-9, ('cavity outside', kind[x], v, lo, hi)
                worst['cav'] = min(worst['cav'], gap)
            # domination
            Z = post[1:].sum(); k = len(F)
            law = {}
            for s in (1, 2, 3):
                for t in itertools.product(range(4), repeat=k):
                    wt = post[s] / Z * np.prod([pi[tt] for tt in t])
                    for y, pr in kern_law(a, s, F, t):
                        law[y] = law.get(y, 0) + wt * pr
            for B in upsets(k):
                g = sum(law.get(y, 0) for y in B) - sum(q ** sum(y) * p ** (k - sum(y)) for y in B)
                worst['dom'] = min(worst['dom'], g)
                assert g > -1e-12, ('domination', g)
            nchecks += 1
        # ---- expand x for real ----
        ch = [(x[0] + DIRS[d][0], x[1] + DIRS[d][1]) for d, _ in F]
        for v in ch:
            state[v] = random.choices(range(4), weights=PIS)[0]
        y = sample(kern_law(a, state[x], F, [state[v] for v in ch]))
        batches.append((x, a, F, ch, y))
        for (d, r), v, yy in zip(F, ch, y):
            pub[v] = yy; parent[v] = x; arrival[v] = d; depth[v] = depth[x] + 1
            kind[v] = 'rc' if x == (0, 0) else ('maj' if r != 'min' else 'min')
            if yy:
                order.append(v)
        # keep BFS order by depth (insertion order already is BFS with sibling order bnd,str,min)
        if len(pub) > NMAX + 6:
            break
print(json.dumps({'runs': runs, 'expansion_checks': nchecks, 'min_domination_margin': worst['dom'],
                  'min_cavity_gap': worst['cav']}))
