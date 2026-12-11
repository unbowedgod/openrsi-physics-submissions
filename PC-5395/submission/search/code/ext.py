"""General extension LP machinery.
A 'system' = ground size m, list of equality rows (dict mask->coef, rhs). Polymatroid constraints added
automatically. Forced zeros: elemental CI terms whose LP maximum is 0 (every realization has them = 0).
DM search: double-Markov instances on forced zeros, each adding a fresh variable W."""
import numpy as np
from itertools import combinations, product
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix
from pm import elemental

_EL = {}
def el_rows(m):
    if m not in _EL:
        _EL[m] = elemental(m)
    return _EL[m]


def mat(rows, m):
    M = lil_matrix((len(rows), (1 << m) - 1))
    for r, d in enumerate(rows):
        for T, c in d.items():
            if T and c:
                M[r, T - 1] += c
    return csr_matrix(M)


class System:
    def __init__(self, m, eqs):
        self.m = m
        self.eqs = list(eqs)
        self._A = None

    def lp(self, obj=None, maximize=False, extra=(), m=None):
        m = m or self.m
        el = el_rows(m)
        A = mat([d for _, d in el], m)
        rows = self.eqs + list(extra)
        E = mat([d for d, _ in rows], m)
        b = np.array([r for _, r in rows], float)
        c = np.zeros((1 << m) - 1)
        if obj:
            for T, v in obj.items():
                c[T - 1] += -v if maximize else v
        return linprog(c, A_ub=-A, b_ub=np.zeros(A.shape[0]), A_eq=E, b_eq=b,
                       bounds=(None, None), method='highs')

    def feasible(self):
        return self.lp().status == 0

    def forced_zero_elementals(self, tol=1e-7):
        """Return set of elemental keys (('CI',i,j,K) or ('FD',i)) forced to 0."""
        z = set()
        for key, d in el_rows(self.m):
            r = self.lp(obj=d, maximize=True)
            if r.status == 0 and -r.fun <= tol:
                z.add(key)
            elif r.status == 3:  # unbounded
                pass
        return z


def ci_zero(zeros, A, B, C, m):
    """I(A;B|C)=0 iff all elemental I(a;b|K)=0, a in A, b in B, C<=K<=ABC-{a,b}."""
    if A & B:
        return False
    for a in range(m):
        if not A >> a & 1:
            continue
        for b in range(m):
            if not B >> b & 1:
                continue
            free = (A | B) & ~(1 << a) & ~(1 << b)
            fl = [i for i in range(m) if free >> i & 1]
            for r in range(len(fl) + 1):
                for sub in combinations(fl, r):
                    K = C | sum(1 << i for i in sub)
                    i, j = min(a, b), max(a, b)
                    if ('CI', i, j, K) not in zeros:
                        return False
    return True


def dm_candidates(zeros, m, mi_positive):
    """(A,B,C,D) with A_|_B|CD and A_|_C|BD, B<C, and I(A;BCD)>0 possible (mi_positive callback)."""
    out = []
    for lab in product(range(5), repeat=m):
        mm = [0] * 5
        for i, l in enumerate(lab):
            mm[l] |= 1 << i
        A, B, C, D = mm[:4]
        if not (A and B and C) or B > C:
            continue
        if ci_zero(zeros, A, B, C | D, m) and ci_zero(zeros, A, C, B | D, m):
            if mi_positive(A, B | C | D):
                out.append((A, B, C, D))
    return out


def w_rows(inst, wbit):
    A, B, C, D = inst
    w = 1 << wbit
    rows = []
    for X in (B | D, C | D):
        rows.append(({X | w: 1, X: -1}, 0))
    Y = B | C | D
    d = {}
    for T, c in ((A | w, 1), (Y | w, 1), (A | Y | w, -1), (w, -1)):
        d[T] = d.get(T, 0) + c
    rows.append(({T: c for T, c in d.items() if c}, 0))
    return rows
