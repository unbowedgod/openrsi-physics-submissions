#!/usr/bin/env python3
"""Independent exact verifier (Python standard library only) for a copy-lemma
certificate of an upper bound on M = sup -Ing/H(ABCD).

Usage: python3 verify.py certificate.json

Checks, in exact rational arithmetic:
 1. every 'shannon' row is an elemental Shannon inequality on the program's variables
    (H(x|all others) or I(x;y|K)) with a nonnegative multiplier;
 2. every 'copy_eq' row is (+/-) one of the copy-lemma equalities of the program,
    regenerated here from the copy string:
      C1 H(F_S W) = H(X_S W), C3 H(F_S X_S' W) = H(X_S F_S' W)  (W subset of Z),
      C2 I(F ; O\\Z | Z) = 0;
 3. every 'sym_eq' row is h(S) - h(gS) for S a subset of abcd and g in G=<(ab),(cd)>;
 4. the identity  Ing - nu*h(abcd) = sum of all rows  holds coordinatewise;
 5. averaging over G removes the symmetry rows, giving an identity over the four
    G-image blocks (sharing only the 15 original coordinates) with only Shannon and
    copy rows -> Ing >= nu*H(abcd) for every joint distribution, so M <= -nu;
 6. (optional) the stored primal point satisfies all rows of the block with
    h(abcd)=1 and Ing = nu, so -nu is the exact optimum of this LP relaxation.
"""
import json, sys, itertools
from fractions import Fraction as Fr

G = [{}, {'a': 'b', 'b': 'a'}, {'c': 'd', 'd': 'c'}, {'a': 'b', 'b': 'a', 'c': 'd', 'd': 'c'}]


def norm(s, order):
    return ''.join(sorted(set(s), key=order.index))


def add_to(acc, d, coef):
    for k, v in d.items():
        if k:
            acc[k] = acc.get(k, 0) + coef * v
            if acc[k] == 0:
                del acc[k]


def cmi(x, y, z, order):
    d = {}
    add_to(d, {norm(x + z, order): 1}, 1); add_to(d, {norm(y + z, order): 1}, 1)
    add_to(d, {norm(x + y + z, order): 1}, -1)
    if z:
        add_to(d, {norm(z, order): 1}, -1)
    return d


def parse(prog):
    letters = list('abcd'); steps = []
    for st in prog.replace(' ', '').split(';'):
        if not st:
            continue
        F, rest = st.split('='); X, Z = rest.split(':')
        assert len(F) == len(X) and not set(X) & set(Z)
        assert all(ch in letters for ch in X + Z) and not any(ch in letters for ch in F)
        assert len(set(F)) == len(F)
        steps.append((F, X, Z, ''.join(letters)))
        letters += list(F)
    return ''.join(letters), steps


def subsets(s):
    for r in range(len(s) + 1):
        for c in itertools.combinations(s, r):
            yield ''.join(c)


def key(d):
    return tuple(sorted(d.items()))


def neg(d):
    return {k: -v for k, v in d.items()}


def copy_equalities(prog):
    order, steps = parse(prog)
    valid = set()
    for F, X, Z, O in steps:
        T = ''.join(str(i) for i in range(len(F)))
        for S in subsets(T):
            for S2 in subsets(T):
                if not S and not S2:
                    continue
                for W in subsets(Z):
                    m1 = norm(W + ''.join(F[int(i)] for i in S) + ''.join(X[int(i)] for i in S2), order)
                    m2 = norm(W + ''.join(X[int(i)] for i in S) + ''.join(F[int(i)] for i in S2), order)
                    if m1 != m2:
                        d = {m1: 1, m2: -1}
                        valid.add(key(d)); valid.add(key(neg(d)))
        rest = ''.join(ch for ch in O if ch not in Z)
        if rest:
            d = cmi(F, rest, Z, order)
            valid.add(key(d)); valid.add(key(neg(d)))
    return order, valid


def ing(order):
    d = {}
    for s, c in (('ab', 1), ('ac', 1), ('ad', 1), ('bc', 1), ('bd', 1), ('a', -1), ('b', -1), ('cd', -1), ('abc', -1), ('abd', -1)):
        d[s] = c
    return d


def main(path):
    C = json.load(open(path))
    prog = C['program']; nu = Fr(C['nu'])
    order, valid = copy_equalities(prog)
    assert order == C['letters'], 'letter order'
    n = len(order)
    total = {}
    # 1. Shannon rows
    for row in C['shannon']:
        if row[0] == 'H':
            x, coef = row[1], Fr(row[2])
            assert x in order
            d = {order: 1}; add_to(d, {norm(order.replace(x, ''), order): 1}, -1)
        else:
            _, x, y, K, coef = row; coef = Fr(coef)
            assert x in order and y in order and x != y and x not in K and y not in K
            assert all(ch in order for ch in K) and len(set(K)) == len(K)
            d = cmi(x, y, K, order)
        assert coef >= 0, ('negative multiplier', row)
        add_to(total, d, coef)
    # 2. copy rows
    for d, coef in C['copy_eq']:
        d = {norm(k, order): v for k, v in d.items()}
        assert key(d) in valid, ('not a copy equality', d)
        add_to(total, d, Fr(coef))
    # 3. symmetry rows
    symvec = {}
    for d, coef in C['sym_eq']:
        ks = list(d.keys())
        assert len(ks) == 2 and sorted(d.values()) == [-1, 1]
        s1, s2 = ks
        assert set(s1) <= set('abcd') and set(s2) <= set('abcd')
        assert any(norm(''.join(g.get(ch, ch) for ch in s1), order) == s2 for g in G), ('not a G-pair', d)
        add_to(total, d, Fr(coef)); add_to(symvec, d, Fr(coef))
    # 4. identity
    target = ing(order); add_to(target, {'abcd': 1}, -nu)
    diff = dict(total); add_to(diff, target, -1)
    assert not diff, ('identity fails', list(diff.items())[:5])
    # 5. G-averaging kills the symmetry part; Ing and h(abcd) are G-invariant
    avg = {}
    for g in G:
        add_to(avg, {norm(''.join(g.get(ch, ch) for ch in s), order): v for s, v in symvec.items()}, 1)
        gi = {norm(''.join(g.get(ch, ch) for ch in s), order): v for s, v in ing(order).items()}
        assert gi == ing(order)
    assert not avg, 'symmetry part does not cancel under G-averaging'
    print('OK certificate: Ing >= (%s) * H(ABCD); M <= %s = %.12f' % (nu, -nu, float(-nu)))
    print('   rows used: %d Shannon, %d copy equalities, %d symmetry (cancel after G-averaging)'
          % (len(C['shannon']), len(C['copy_eq']), len(C['sym_eq'])))
    # 6. primal optimality (optional)
    if 'primal_full' in C:
        h = {norm(k, order): Fr(v) for k, v in C['primal_full'].items()}
        assert len(h) == 2 ** n - 1
        def val(d):
            return sum(v * h[k] for k, v in d.items())
        full = order
        for x in order:
            assert val({full: 1, norm(full.replace(x, ''), order): -1}) >= 0 if len(order) > 1 else True
        cnt = 0
        for x, y in itertools.combinations(order, 2):
            rest = ''.join(ch for ch in order if ch not in (x, y))
            for K in subsets(rest):
                assert val(cmi(x, y, K, order)) >= 0, ('primal violates', x, y, K); cnt += 1
        for kk in valid:
            assert val(dict(kk)) == 0, ('primal violates copy eq', kk)
        for g in G:
            for s in subsets('abcd'):
                if s:
                    assert h[s] == h[norm(''.join(g.get(ch, ch) for ch in s), order)]
        assert h['abcd'] == 1 and val(ing(order)) == nu
        print('OK primal: feasible point with h(abcd)=1, Ing=%s (checked %d elemental rows) -> LP optimum is exactly %s' % (nu, cnt + n, -nu))


if __name__ == '__main__':
    main(sys.argv[1])
