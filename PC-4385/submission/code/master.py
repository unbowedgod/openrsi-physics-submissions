"""Collinear-limit master equations for every SO(N) colour structure of the six-gluon NMHV
selected component, following the projection argument of arXiv:2610.02124 (sec. 2, App. A-C).

For colour structure c:   sum_T K_T [A4col(T+a) * A4col(T^c+a)]_c  evaluated on the locus  = 0.
K_T are the one-group scalar-parity quotients PP(U_T)/s_T|coll of 2610.02124 App. C (common eps/2 dropped).
"""
import itertools, sympy as sp

x1, x2, x3 = sp.symbols('x1 x2 x3')
x4 = -x1 - x2 - x3
g2, k2 = sp.symbols('g2 k2')          # g^2, kappa^2
FS, FD = sp.Function('FS'), sp.Function('FD')

# two-particle invariants on the locus p6=p3, s123=s234=s345=0  (2610.02124 eq. all-pair-invariants)
S2 = {(2,3):x1,(2,6):x1,(3,4):x2,(4,6):x2,(3,5):x3,(5,6):x3,(1,3):x4,(1,6):x4,
      (1,2):x2+x3,(4,5):-x2-x3,(1,4):x1+x3,(2,5):-x1-x3,(1,5):x1+x2,(2,4):-x1-x2,(3,6):0}
def s(i, j): return S2[(min(i,j), max(i,j))]

CHANNELS = {(1,2,3):x2+x3, (2,3,4):-(x1+x2), (3,4,5):-(x2+x3),
            (1,3,4):x1+x3, (1,3,5):x1+x2, (1,4,6):-(x1+x3)}

def canon(tr):
    """SO(N): tr cyclic, tr(w) = (-1)^|w| tr(reverse w). Returns (sign, canonical tuple) or (0,None)."""
    n = len(tr)
    if n == 1: return 0, None
    best = None
    for sgn, w in ((1, tr), ((-1)**n, tr[::-1])):
        for r in range(n):
            c = w[r:] + w[:r]
            if best is None or c < best[1]: best = (sgn, c)
    return best

def canon_struct(traces):
    sgn, out = 1, []
    for t in traces:
        sg, c = canon(t)
        if sg == 0: return 0, None
        sgn *= sg; out.append(c)
    return sgn, tuple(sorted(out, key=lambda c: (len(c), c)))

def a4col(l, sinv):
    """colour-dressed reduced 4-pt function for ordered legs l (one may be 'a'); returns [(coef, traces)]."""
    l1, l2, l3, l4 = l
    S, T, U = sinv(l1,l2), sinv(l1,l4), sinv(l1,l3)
    return [(FS(S,T), [(l1,l2,l3,l4)]), (FS(U,S), [(l1,l3,l4,l2)]), (FS(T,U), [(l1,l4,l2,l3)]),
            (FD(S,T), [(l1,l2),(l3,l4)]), (FD(U,S), [(l1,l3),(l2,l4)]), (FD(T,U), [(l1,l4),(l2,l3)])]

def contract(L, R):
    """sum over internal adjoint index 'a': tr(X a) tr(a Y) = 1/2 [tr(XY) - (-1)^|Y| tr(X Y^R)]."""
    tl = [t for t in L if 'a' in t][0]; tr_ = [t for t in R if 'a' in t][0]
    i = tl.index('a'); X = (tl[i+1:] + tl[:i])
    j = tr_.index('a'); Y = (tr_[j+1:] + tr_[:j])
    rest = [t for t in L if t is not tl] + [t for t in R if t is not tr_]
    return [(sp.Rational(1,2), rest + [X + Y]), (-sp.Rational(1,2)*(-1)**len(Y), rest + [X + Y[::-1]])]

def channel_terms(T):
    Tc = tuple(sorted(set(range(1,7)) - set(T)))
    def mk(side):
        def sinv(i, j):
            if 'a' in (i, j):
                x = j if i == 'a' else i
                y, z = [w for w in side if w != x]
                return s(y, z)
            return s(i, j)
        return sinv
    out = {}
    for cL, trL in a4col(T + ('a',), mk(T)):
        for cR, trR in a4col(Tc + ('a',), mk(Tc)):
            for c, trs in contract(trL, trR):
                sg, key = canon_struct(trs)
                if sg == 0: continue
                out[key] = out.get(key, 0) + sg * c * cL * cR
    return out

def all_equations():
    eqs = {}
    for T, K in CHANNELS.items():
        for key, v in channel_terms(T).items():
            eqs[key] = eqs.get(key, 0) + K * v
    return eqs

def safe(key):
    """colour structure has no s36 singularity at the locus."""
    for t in key:
        if set(t) == {3, 6}: return False
        if len(t) >= 3 and 3 in t and 6 in t:
            i, j = t.index(3), t.index(6)
            if (i - j) % len(t) in (1, len(t) - 1): return False
    return True

def sector(key):
    return {(6,):'ST', (2,4):'MIX', (3,3):'33', (2,2,2):'TRIPLE'}[tuple(sorted(len(t) for t in key))]

if __name__ == '__main__':
    eqs = all_equations()
    for key in sorted(eqs, key=lambda k: (sector(k), k)):
        print(sector(key), key, 'safe' if safe(key) else 'UNSAFE', '| channels:', len(sp.Add.make_args(sp.expand(eqs[key]))))
