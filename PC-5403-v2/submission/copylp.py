"""Copy-lemma LP outer bound for M = sup -Ing/H(ABCD).

Program syntax (Chang 2026 / DFZ): steps separated by ';', step 'F=X:Z' with
F new letters, X existing letters (same length), Z existing letters.
Originals are a,b,c,d (bits 0..3).

Uses G-symmetry: the union of the 4 G-images of a program has the same LP
optimum as one block with G-symmetric original coordinates (averaging argument).
"""
import itertools, sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ORIG = 'abcd'


def parse(prog):
    letters = list(ORIG)
    steps = []
    for st in prog.replace(' ', '').split(';'):
        if not st:
            continue
        f, rest = st.split('=')
        x, z = rest.split(':')
        assert len(f) == len(x), st
        for ch in x + z:
            assert ch in letters, (st, ch)
        assert not set(x) & set(z), st
        steps.append((list(f), list(x), list(z), list(letters)))
        for ch in f:
            assert ch not in letters
            letters.append(ch)
    return letters, steps


def subsets(items):
    for r in range(len(items) + 1):
        yield from itertools.combinations(items, r)


def build(progs, sym=True):
    """progs: list of program strings; each gets its own block sharing the 15
    original coords. Returns dict with sparse rows."""
    cols = {}  # (block, mask) -> col ; original masks shared with block=-1

    def col(b, m):
        if m == 0:
            return None
        key = (-1, m) if m < 16 else (b, m)
        if key not in cols:
            cols[key] = len(cols)
        return cols[key]

    for m in range(1, 16):
        col(0, m)
    ineq = []  # list of dict col->coef, meaning sum >= 0
    eq = []    # list of dict, sum == 0
    tags_in, tags_eq = [], []

    def add(rows, d, tag, tags):
        d = {k: v for k, v in d.items() if k is not None and v != 0}
        # merge
        if d:
            rows.append(d)
            tags.append(tag)

    def term(d, b, m, c):
        k = col(b, m)
        if k is not None:
            d[k] = d.get(k, 0) + c

    for b, prog in enumerate(progs):
        letters, steps = parse(prog)
        n = len(letters)
        idx = {ch: i for i, ch in enumerate(letters)}
        full = (1 << n) - 1
        for i in range(n):
            d = {}
            term(d, b, full, 1); term(d, b, full ^ (1 << i), -1)
            add(ineq, d, ('H', b, i), tags_in)
        for i, j in itertools.combinations(range(n), 2):
            others = [k for k in range(n) if k not in (i, j)]
            for r in range(len(others) + 1):
                for K in itertools.combinations(others, r):
                    km = sum(1 << k for k in K)
                    d = {}
                    term(d, b, km | 1 << i, 1); term(d, b, km | 1 << j, 1)
                    term(d, b, km | 1 << i | 1 << j, -1); term(d, b, km, -1)
                    add(ineq, d, ('I', b, i, j, km), tags_in)
        seen = set()
        for (F, X, Z, O) in steps:
            T = range(len(F))
            fm = [1 << idx[c] for c in F]
            xm = [1 << idx[c] for c in X]
            zm = sum(1 << idx[c] for c in Z)
            om = sum(1 << idx[c] for c in O)
            Fall = sum(fm)
            Wsets = [sum(1 << idx[c] for c in W) for W in subsets(Z)]

            def eqpair(m1, m2, tag):
                if m1 == m2:
                    return
                key = (min(m1, m2), max(m1, m2))
                if key in seen:
                    return
                seen.add(key)
                d = {}
                term(d, b, m1, 1); term(d, b, m2, -1)
                add(eq, d, tag, tags_eq)
            for S in subsets(T):
                for S2 in subsets(T):
                    if not S and not S2:
                        continue
                    for w in Wsets:
                        # C1 when S2 empty; C3 general: H(F_S X_S2 W)=H(X_S F_S2 W)
                        m1 = w | sum(fm[s] for s in S) | sum(xm[s] for s in S2)
                        m2 = w | sum(xm[s] for s in S) | sum(fm[s] for s in S2)
                        eqpair(m1, m2, ('C', b))
            # C2: I(F; O\Z | Z) = 0
            rest = om & ~zm
            if rest:
                d = {}
                term(d, b, Fall | zm, 1); term(d, b, rest | zm, 1)
                term(d, b, Fall | om, -1); term(d, b, zm, -1)
                add(eq, d, ('CI', b), tags_eq)
    if sym:
        perms = [{0: 1, 1: 0, 2: 2, 3: 3}, {0: 0, 1: 1, 2: 3, 3: 2}]
        for p in perms:
            for m in range(1, 16):
                gm = sum(1 << p[i] for i in range(4) if m >> i & 1)
                if gm > m:
                    add(eq, {col(0, m): 1, col(0, gm): -1}, ('sym',), tags_eq)
    return dict(ncol=len(cols), ineq=ineq, eq=eq, tags_in=tags_in,
                tags_eq=tags_eq, cols=cols)


def ing_vec(n):
    # Ing = hAB+hAC+hAD+hBC+hBD - hA - hB - hCD - hABC - hABD ; a=1,b=2,c=4,d=8
    c = np.zeros(n)
    for m in (3, 5, 9, 6, 10):
        c[m - 1] += 1
    for m in (1, 2, 12, 7, 11):
        c[m - 1] -= 1
    return c


def tomat(rows, n):
    r, cidx, v = [], [], []
    for i, d in enumerate(rows):
        for k, x in d.items():
            r.append(i); cidx.append(k); v.append(x)
    return coo_matrix((v, (r, cidx)), shape=(len(rows), n)).tocsr()


def solve(progs, sym=True, extra_eq=None):
    P = build(progs, sym)
    n = P['ncol']
    Aub = -tomat(P['ineq'], n)
    eqrows = list(P['eq']) + [{15 - 1: 1}]
    if extra_eq:
        eqrows += extra_eq
    Aeq = tomat(eqrows, n)
    beq = np.zeros(len(eqrows)); beq[len(P['eq'])] = 1
    if extra_eq:
        beq[len(P['eq']) + 1:] = [e.pop('rhs', 0) if False else 0 for e in extra_eq]
    res = linprog(ing_vec(n), A_ub=Aub, b_ub=np.zeros(Aub.shape[0]), A_eq=Aeq,
                  b_eq=beq, bounds=(0, None), method='highs')
    return res, P


if __name__ == '__main__':
    progs = sys.argv[1:] or ['rs=bd:ac;tu=cd:abs;v=b:acrst;w=b:crstv']
    res, P = solve(progs)
    print(res.status, -res.fun, 19 / 124, 5 / 32, P['ncol'], len(P['ineq']), len(P['eq']))
    print('orig', np.round(res.x[:15], 6))
