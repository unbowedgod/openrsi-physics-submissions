"""Independent implementation of the Wagner/Erickson signed-square form (Erickson thesis, Sec. 5.2-5.3.1):
   SOSform = sum_S x^S A(S)^2,  A(S) = sum over exceptional F (F+e, F+f forests, F+e+f has a cycle C(F)
   through e and f) with S <= C(F)-{e,f} of c(S,C(F)) x^(F-S).
Signs c(S,C) = s*t: orient each edge from lower to higher vertex; components of S+{e,f} along C; each
component's representative by priority e, f, then edge order; s = prod o(rep) (o = +1 iff rep has the
same orientation as e around C); t = sign of the cyclic order of the representatives (read in e's
direction starting at e) as a permutation of the (e, f, lex) order."""
import itertools
from collections import defaultdict
from layers import read, forests, code

def cycle_through(n, Fedges, e, f):
    """F + e + f has a unique cycle containing e and f. Return the cycle as list of (edge_id, oriented_same_as_traversal)
    traversed starting with e from tail to head. Fedges: dict id->(u,v); e,f ids in same dict."""
    adj = defaultdict(list)
    for g, (u, v) in Fedges.items():
        if g == e: continue
        adj[u].append((v, g)); adj[v].append((u, g))
    a, b = Fedges[e]  # a < b: traverse e from a to b, then path b -> a avoiding e
    parent = {b: None}; stack = [b]
    while stack:
        x = stack.pop()
        for y, g in adj[x]:
            if y not in parent: parent[y] = (x, g); stack.append(y)
    assert a in parent
    # path from b to a: reconstruct a -> ... -> b then reverse
    path = []; y = a
    while parent[y] is not None:
        x, g = parent[y]; path.append((x, y, g)); y = x
    path.reverse()  # now edges from b to a: (x,y,g) traversed x -> y
    cyc = [(e, True)]
    for x, y, g in path:
        u, v = Fedges[g]
        cyc.append((g, (u, v) == (x, y)))
    return cyc

def sign(cyc, S, e, f, order):
    sel = set(S) | {e, f}
    L = len(cyc)
    ids = [g for g, _ in cyc]
    reps = []; s = 1
    for i in range(L):
        if ids[i] in sel and ids[(i - 1) % L] not in sel:
            best = None; j = i
            while ids[j % L] in sel:
                g, o = cyc[j % L]
                pr = order[g]
                if best is None or pr < best[0]: best = (pr, o)
                j += 1
                if j - i > L: break
            reps.append(best[0]); s *= 1 if best[1] else -1
    if len(sel) == L:  # whole cycle selected (cannot happen: F+e+f cycle minus... keep safe)
        pass
    if not reps: return 1  # S+e+f is the whole cycle: one component, representative e
    # rotate so e (priority 0) first
    r = reps.index(0); reps = reps[r:] + reps[:r]
    inv = sum(1 for i in range(len(reps)) for j in range(i) if reps[j] > reps[i])
    return s * (-1) ** inv

def form(path):
    n, E, e, f = read(path)
    E = [tuple(sorted(x)) for x in E]
    others = [i for i in range(len(E)) if i not in (e, f)]
    k = len(others)
    pos = {g: i for i, g in enumerate(others)}
    order = {e: 0, f: 1}
    for g in sorted(others, key=lambda g: E[g]): order[g] = 2 + len(order) - 2
    ed = [E[g] for g in others]
    blocks = defaultdict(lambda: defaultdict(int))  # S mask -> {code(F-S): coef}
    (a, b), (c, d) = E[e], E[f]
    def find(p, x):
        while p[x] != x: x = p[x]
        return x
    for mask, p in forests(n, ed):
        ra, rb, rc, rd = (find(p, v) for v in (a, b, c, d))
        if ra == rb or rc == rd: continue
        if not ({ra, rb} == {rc, rd}): continue  # F+e+f is a forest unless e and f join the same two components
        Fed = {others[i]: ed[i] for i in range(k) if mask >> i & 1}
        Fed[e] = E[e]; Fed[f] = E[f]
        cyc = cycle_through(n, Fed, e, f)
        inner = [g for g, _ in cyc if g not in (e, f)]
        for r in range(len(inner) + 1):
            for S in itertools.combinations(inner, r):
                sm = sum(1 << pos[g] for g in S)
                blocks[sm][code(mask & ~sm, k)] += sign(cyc, S, e, f, order)
    return k, blocks

def sosform(k, blocks):
    out = defaultdict(int)
    for sm, A in blocks.items():
        sh = code(sm, k); it = [(u, v) for u, v in A.items() if v]
        for i, (u, s) in enumerate(it):
            out[sh + 2 * u] += s * s
            for w, t in it[i + 1:]: out[sh + u + w] += 2 * s * t
    return out

def form_sc(path):
    """Like form(), but returns per (S, C) positive polynomials a[S][C] = {code(F-S): count} and default signs."""
    n, E, e, f = read(path)
    E = [tuple(sorted(x)) for x in E]
    others = [i for i in range(len(E)) if i not in (e, f)]
    k = len(others); pos = {g: i for i, g in enumerate(others)}
    order = {e: 0, f: 1}
    for g in sorted(others, key=lambda g: E[g]): order[g] = len(order)
    ed = [E[g] for g in others]
    a = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
    sg = {}
    (pa, pb), (pc, pd) = E[e], E[f]
    def find(p, x):
        while p[x] != x: x = p[x]
        return x
    for mask, p in forests(n, ed):
        ra, rb, rc, rd = (find(p, v) for v in (pa, pb, pc, pd))
        if ra == rb or rc == rd or {ra, rb} != {rc, rd}: continue
        Fed = {others[i]: ed[i] for i in range(k) if mask >> i & 1}; Fed[e] = E[e]; Fed[f] = E[f]
        cyc = cycle_through(n, Fed, e, f)
        inner = [g for g, _ in cyc if g not in (e, f)]
        cm = sum(1 << pos[g] for g in inner)
        for r in range(len(inner) + 1):
            for S in itertools.combinations(inner, r):
                sm = sum(1 << pos[g] for g in S)
                a[sm][cm][code(mask & ~sm, k)] += 1
                sg[(sm, cm)] = sign(cyc, S, e, f, order)
    return k, a, sg
