"""Independent tools for the (X,Y,A,B) local polytope: vertices, symmetry group as permutations
of vertices, facet checks via exact rational rank, slack-vector canonical forms."""
import itertools, numpy as np
from fractions import Fraction

def setup(X, Y, A, B):
    coords = [(a, b, x, y) for x in range(X) for y in range(Y) for a in range(A) for b in range(B)]
    cidx = {c: i for i, c in enumerate(coords)}
    strat = [(fa, fb) for fa in itertools.product(range(A), repeat=X) for fb in itertools.product(range(B), repeat=Y)]
    sidx = {s: i for i, s in enumerate(strat)}
    V = np.array([[1 if (fa[c[2]] == c[0] and fb[c[3]] == c[1]) else 0 for c in coords] for fa, fb in strat], dtype=np.int64)
    return coords, cidx, strat, sidx, V

def group_vertex_perms(X, Y, A, B, strat, sidx):
    """All group elements as permutations of vertex indices (full group, explicit)."""
    perms = []
    Aops = [(sx, sig) for sx in itertools.permutations(range(X)) for sig in itertools.product(list(itertools.permutations(range(A))), repeat=X)]
    Bops = [(sy, sig) for sy in itertools.permutations(range(Y)) for sig in itertools.product(list(itertools.permutations(range(B))), repeat=Y)]
    def applyA(op, fa):  # new strategy: fa'(x) = sig[x](fa(sx^-1? )) -- any consistent bijection is fine
        sx, sig = op
        return tuple(sig[x][fa[sx[x]]] for x in range(X))
    def applyB(op, fb):
        sy, sig = op
        return tuple(sig[y][fb[sy[y]]] for y in range(Y))
    swap = [False] + ([True] if (X == Y and A == B) else [])
    for sw in swap:
        for oa in Aops:
            for ob in Bops:
                p = np.empty(len(strat), dtype=np.int32)
                for i, (fa, fb) in enumerate(strat):
                    na, nb = applyA(oa, fa), applyB(ob, fb)
                    if sw: na, nb = nb, na
                    p[i] = sidx[(na, nb)]
                perms.append(p)
    return np.array(perms)

def rank_exact(rows):
    """Exact rank over Q of integer matrix rows (list of lists) via fraction-free elimination."""
    M = [list(map(int, r)) for r in rows]
    if not M: return 0
    n = len(M[0]); r = 0
    for c in range(n):
        piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f, g = M[i][c], M[r][c]
                M[i] = [g * M[i][k] - f * M[r][k] for k in range(n)]
                # reduce by gcd to keep numbers small
                from math import gcd
                h = 0
                for v in M[i]: h = gcd(h, v)
                if h > 1: M[i] = [v // h for v in M[i]]
        r += 1
        if r == len(M): break
    return r
