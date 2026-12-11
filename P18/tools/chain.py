"""Reduced chain model (heuristic, optimistic): every vertex has exactly two fresh majority slots, no minority slot,
siblings' subtrees ignored.  Kernel K(y | s, tau1, tau2) arbitrary (tau = child is '10' or 'o' = 01/11).
Returns min domination margin over the invariant v-interval.  Used only to gauge what kernel design could gain."""
import itertools, sys
import numpy as np
from scipy.optimize import minimize

# child type probabilities given nonempty-ness: states 01,10,11 ; tau(10)='t', else 'o'
def setup(q):
    p = 1 - q
    pi = {'00': q * q, '01': q * p, '10': p * q, '11': p * p}
    return p, pi

STATES = ['00', '01', '10', '11']
SENDERS = ['W', 'S1', 'S2']   # 01, 10, 11 in oriented coords


def conn(s, t):
    if t == '00':
        return 0
    if s == 'W':
        return int(t in ('01', '11'))
    return 1


def tau(t):
    return 't' if t == '10' else 'o'


def kernel_from(theta):
    """theta -> K[(s, n, tau1, tau2)] = distribution over y.  Param layout: for W: (o,o) [a10,a00], (o) [e];
    for S1,S2: (o,o) [a10,a00], (t,t) [a10,a00], (t,o) [a10,a01,a00], (o) [e], (t) [e]."""
    it = iter(list(theta))

    def nxt():
        return min(max(next(it), 0.0), 1.0)

    def dist(a10, a01, a00):
        tot = a10 + a01 + a00
        if tot > 1:
            a10, a01, a00 = a10 / tot, a01 / tot, a00 / tot
        return {(1, 1): 1 - a10 - a01 - a00, (1, 0): a10, (0, 1): a01, (0, 0): a00}
    K = {}
    for s in SENDERS:
        pairs = [('o', 'o')] if s == 'W' else [('o', 'o'), ('t', 't'), ('t', 'o')]
        for t1, t2 in pairs:
            if t1 == t2:
                a, z = nxt(), nxt()
                K[(s, (1, 1), t1, t2)] = dist(a, a, z)
            else:
                a, b, z = nxt(), nxt(), nxt()
                d = dist(a, b, z)
                K[(s, (1, 1), t1, t2)] = d
                K[(s, (1, 1), t2, t1)] = {(y[1], y[0]): v for y, v in d.items()}
        for t1 in (['o'] if s == 'W' else ['o', 't']):
            e = nxt()
            K[(s, (1, 0), t1, None)] = {(1, 0): 1 - e, (0, 0): e}
    return K


NPAR = None


def kern_y(K, s, t1, t2):
    n1, n2 = conn(s, t1), conn(s, t2)
    if n1 and n2:
        return K[(s, (1, 1), tau(t1), tau(t2))]
    if n1:
        return K[(s, (1, 0), tau(t1), None)]
    if n2:
        d = K[(s, (1, 0), tau(t2), None)]
        return {(y[1], y[0]): v for y, v in d.items()}
    return {(0, 0): 1.0}


def evaluate(theta, q, it=400):
    p, pi = setup(q)
    K = kernel_from(theta)

    def weights(v):
        return {'W': q, 'S1': q * v, 'S2': p}

    def child_v(v, y2):
        # cavity of child 1 given record (1, y2)
        wt = {}
        for t1 in STATES:
            acc = 0.0
            for s, ws in weights(v).items():
                for t2 in STATES:
                    acc += ws * pi[t2] * kern_y(K, s, t1, t2).get((1, y2), 0.0)
            wt[t1] = acc   # likelihood factor (prior of t1 not included)
        if wt['01'] <= 0:
            return None, None
        return wt['10'] / wt['01'], wt['11'] / wt['01']

    lo, hi = 1.0, 1.0
    for _ in range(it):
        cands = []
        for v in (lo, hi):
            for y2 in (0, 1):
                cv, r11 = child_v(v, y2)
                if cv is not None:
                    cands.append(cv)
        nlo, nhi = min([lo] + cands), max([hi] + cands)
        if abs(nlo - lo) < 1e-15 and abs(nhi - hi) < 1e-15:
            break
        lo, hi = nlo, nhi
    # check P11/P01 ratio stays 1 (equal treatment)
    worst = 1e9
    for v in (lo, hi):
        w = weights(v)
        Z = sum(w.values())
        law = {}
        for s, ws in w.items():
            for t1 in STATES:
                for t2 in STATES:
                    for y, pr in kern_y(K, s, t1, t2).items():
                        law[y] = law.get(y, 0) + ws / Z * pi[t1] * pi[t2] * pr
        g = [law.get((1, 1), 0) - q * q,
             law.get((1, 1), 0) + law.get((1, 0), 0) - q,
             law.get((1, 1), 0) + law.get((0, 1), 0) - q,
             1 - law.get((0, 0), 0) - (1 - p * p)]
        worst = min(worst, min(g))
    return worst, lo, hi


def count_params():
    return 3 + 2 * (2 + 2 + 3 + 2)


if __name__ == '__main__':
    NP = count_params()
    print('params', NP)
    def obj(th, q):
        return -evaluate(th, q)[0]
    # LtS-like start: strong (o,o): d,d ; (t,o): 2d to 10 (=publish 10 child) ; (t,t): d,d
    rng = np.random.default_rng(0)
    best_q = None
    for q in [float(x) for x in sys.argv[1:]]:
        best = (1e9, None)
        for trial in range(12):
            th0 = rng.random(NP) * 0.08
            res = minimize(obj, th0, args=(q,), method='Nelder-Mead', options={'maxfev': 6000, 'xatol': 1e-9, 'fatol': 1e-12})
            res = minimize(obj, res.x, args=(q,), method='Nelder-Mead', options={'maxfev': 6000, 'xatol': 1e-10, 'fatol': 1e-13})
            if res.fun < best[0]:
                best = (res.fun, res.x)
        print(q, 'margin', -best[0], evaluate(best[1], q), np.round(best[1], 4).tolist(), flush=True)


def evaluate_fast(theta, q, it=2000):
    p, pi = setup(q)
    K = kernel_from(theta)
    # A[y2][s][t1] = sum_t2 pi(t2) K((1,y2)|s,t1,t2);  L[s][y] = sum pi pi K
    A = {y2: {s: {t1: sum(pi[t2] * kern_y(K, s, t1, t2).get((1, y2), 0.0) for t2 in STATES) for t1 in STATES}
              for s in SENDERS} for y2 in (0, 1)}
    Ls = {s: {} for s in SENDERS}
    for s in SENDERS:
        for t1 in STATES:
            for t2 in STATES:
                for y, pr in kern_y(K, s, t1, t2).items():
                    Ls[s][y] = Ls[s].get(y, 0) + pi[t1] * pi[t2] * pr
    coef = {}
    for y2 in (0, 1):
        a = A[y2]
        # numerator (t1=10): q*a[W][10] + q v a[S1][10] + p a[S2][10]
        coef[y2] = (q * a['W']['10'] + p * a['S2']['10'], q * a['S1']['10'],
                    q * a['W']['01'] + p * a['S2']['01'], q * a['S1']['01'])
    def f(v, y2):
        n0, n1, d0, d1 = coef[y2]
        den = d0 + d1 * v
        return (n0 + n1 * v) / den if den > 0 else 1.0
    lo, hi = 1.0, 1.0
    for _ in range(it):
        nlo = min(lo, f(lo, 0), f(lo, 1), f(hi, 0), f(hi, 1))
        nhi = max(hi, f(lo, 0), f(lo, 1), f(hi, 0), f(hi, 1))
        if nlo == lo and nhi == hi:
            break
        lo, hi = nlo, nhi
    worst = 1e9
    for v in (lo, hi):
        w = {'W': q, 'S1': q * v, 'S2': p}; Z = q + q * v + p
        law = {y: sum(w[s] * Ls[s].get(y, 0) for s in SENDERS) / Z for y in ((0, 0), (0, 1), (1, 0), (1, 1))}
        g = [law[(1, 1)] - q * q, law[(1, 1)] + law[(1, 0)] - q, law[(1, 1)] + law[(0, 1)] - q,
             1 - law[(0, 0)] - (1 - p * p)]
        worst = min(worst, min(g))
    return worst, lo, hi
