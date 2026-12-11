"""Faster solve: merge columns identified by pairwise copy equalities (union-find),
dedupe rows. Same LP value as copylp.solve."""
import numpy as np, time, sys
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import copylp


def reduce(P):
    n = P['ncol']
    par = list(range(n))
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    other = []
    for d in P['eq']:
        if len(d) == 2 and sorted(d.values()) == [-1, 1]:
            a, b = d.keys(); ra, rb = f(a), f(b)
            if ra != rb:
                par[max(ra, rb)] = min(ra, rb)
        else:
            other.append(d)
    roots = sorted({f(i) for i in range(n)})
    rid = {r: i for i, r in enumerate(roots)}
    m = [rid[f(i)] for i in range(n)]
    def mapd(d):
        o = {}
        for k, v in d.items():
            o[m[k]] = o.get(m[k], 0) + v
        return tuple(sorted((k, v) for k, v in o.items() if v))
    ineq = {}
    for i, d in enumerate(P['ineq']):
        t = mapd(d)
        if t and t not in ineq:
            ineq[t] = i
    eqs = {}
    for d in other:
        t = mapd(d)
        if t and t not in eqs:
            eqs[t] = 1
    return len(roots), m, list(ineq.keys()), list(eqs.keys())


def tomat(rows, n):
    r, c, v = [], [], []
    for i, d in enumerate(rows):
        for k, x in d:
            r.append(i); c.append(k); v.append(x)
    return coo_matrix((v, (r, c)), shape=(len(rows), n)).tocsr()


def solve(progs, sym=True, method='highs-ds', fix=None):
    """fix: optional dict orig_mask->value to test extension feasibility."""
    P = copylp.build(progs, sym)
    nr, m, ineq, eqs = reduce(P)
    c = np.zeros(nr)
    for k, v in enumerate(copylp.ing_vec(P['ncol'])):
        if v:
            c[m[k]] += v
    eqs = list(eqs) + [((m[14], 1),)]
    beq = [0] * (len(eqs) - 1) + [1]
    if fix:
        for mk, val in fix.items():
            eqs.append(((m[mk - 1], 1),)); beq.append(val)
    res = linprog(c, A_ub=-tomat(ineq, nr), b_ub=np.zeros(len(ineq)), A_eq=tomat(eqs, nr),
                  b_eq=np.array(beq, float), bounds=(0, None), method=method)
    res.orig = None if res.x is None else res.x[[m[k] for k in range(15)]]
    return res, (nr, len(ineq), len(eqs))


if __name__ == '__main__':
    progs = sys.argv[1:]
    t = time.time()
    r, sz = solve(progs)
    print(r.status, -r.fun if r.status == 0 else None, sz, '%.1fs' % (time.time() - t))
