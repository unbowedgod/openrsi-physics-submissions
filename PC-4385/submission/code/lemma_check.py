"""R5: checks for the colour-by-colour remainder lemma (proof.md Sec. 2.4).

(1) Local geometry at generic collinear-locus points, in the 2610.02124 App. B chart (8 coordinates xi):
    - each of the six channel invariants s_T vanishes and has nonzero gradient (smooth germ, hence prime);
    - every pair of gradients is linearly independent (pairwise non-associate primes);
    - rank of all six gradients (they are dependent: not normal crossing, which the UFD argument does not need);
    - every other 2-particle invariant except s36, the other four 3-particle invariants, and every four-point
      argument used by the channel products (x1..x4, x1+x2, x2+x3, x1+x3) are nonzero.
(2) Grassmann algebra for every channel T, including the non-planar 134, 135, 146, at generic (off-locus) spinors:
    - R U_T = U_T, with R: eta^1 -> -eta^1, eta^2 -> eta^2, hat-eta_1' <-> hat-eta_2';
    - Qbar = sum_i lt_i d/d eta_i annihilates hat-Gamma_T, hatQbar = sum_i lam_i d/d hat-eta_i annihilates Gamma_T.
(3) PP(U_T) is divisible by s_T as a polynomial in the chart (so K_T = PP(U_T)/s_T is regular everywhere), all six T.
"""
import random, itertools, sympy as sp
from kt_check import kinematics, locus_point, U_projections, perm_sign

rng = random.Random(43855)
CH = [(1, 2, 3), (2, 3, 4), (3, 4, 5), (1, 3, 4), (1, 3, 5), (1, 4, 6)]
X = sp.symbols('xi0:8')

lam, lt, ang, sq = kinematics(list(X))
s2 = lambda i, j: sp.expand(ang(i, j) * sq(i, j))
s3 = lambda T: sp.expand(s2(T[0], T[1]) + s2(T[0], T[2]) + s2(T[1], T[2]))

def part1():
    ok = True
    grads = {T: [sp.diff(s3(T), v) for v in X] for T in CH}
    others3 = [T for T in itertools.combinations(range(1, 7), 3) if 1 in T and T not in CH and
               tuple(sorted(set(range(1, 7)) - set(T))) not in CH]
    for trial in range(4):
        pt = locus_point()
        while any(v.has(sp.zoo) for v in map(sp.sympify, pt)): pt = locus_point()  # chart pole at x5 = -1
        P = dict(zip(X, pt))
        val = lambda f: sp.nsimplify(f.subs(P))
        G = sp.Matrix([[val(g) for g in grads[T]] for T in CH])
        z = all(val(s3(T)) == 0 for T in CH)
        nz = all(any(x != 0 for x in G.row(k)) for k in range(6))
        pair = all(G.extract([i, j], list(range(8))).rank() == 2 for i, j in itertools.combinations(range(6), 2))
        o2 = all(val(s2(i, j)) != 0 for i, j in itertools.combinations(range(1, 7), 2) if (i, j) != (3, 6))
        o3 = all(val(s3(T)) != 0 for T in others3)
        x1, x2, x3 = val(s2(2, 3)), val(s2(3, 4)), val(s2(5, 6)); x4 = -x1 - x2 - x3
        args = all(v != 0 for v in (x1, x2, x3, x4, x1 + x2, x2 + x3, x1 + x3))
        s36 = val(s2(3, 6))
        print(f'locus point {trial}: six s_T vanish {z}; gradients nonzero {nz}; pairwise independent {pair}; '
              f'rank of six gradients {G.rank()}; other s_ij != 0 {o2} (s36 = {s36}); other four s_ijk != 0 {o3} '
              f'({len(others3)} checked); 4-pt arguments != 0 {args}')
        ok &= z and nz and pair and o2 and o3 and args and s36 == 0 and len(others3) == 4
    return ok

# --- Grassmann algebra: monomial = sorted tuple of generator labels, value = coefficient --------------------
def gmul(A, B):
    out = {}
    for ma, ca in A.items():
        for mb, cb in B.items():
            if set(ma) & set(mb): continue
            seq = ma + mb
            idx = sorted(range(len(seq)), key=lambda k: seq[k])
            key = tuple(seq[k] for k in idx)
            out[key] = out.get(key, 0) + perm_sign(idx) * ca * cb
    return {k: v for k, v in out.items() if v != 0}

def lin(coeffs):  # {generator: coefficient} -> Grassmann element
    return {(g,): c for g, c in coeffs.items() if c != 0}

def deriv(A, g):  # left derivative d/dg
    out = {}
    for m, c in A.items():
        if g in m:
            k = m.index(g); out[m[:k] + m[k + 1:]] = out.get(m[:k] + m[k + 1:], 0) + (-1) ** k * c
    return out

def U_T(T, ang, sq):
    a, b, c = T
    # generators: ('e', I, leg) for eta^I (I=1,2) and ('h', I, leg) for hat-eta_{I'} (I'=1,2)
    Gh = lambda I: lin({('e', I, c): sq(a, b), ('e', I, a): sq(b, c), ('e', I, b): sq(c, a)})
    Gm = lambda I: lin({('h', I, c): ang(a, b), ('h', I, a): ang(b, c), ('h', I, b): ang(c, a)})
    return gmul(gmul(gmul(Gh(1), Gh(2)), Gm(1)), Gm(2)), Gh(1), Gm(1)

def R(A):
    out = {}
    for m, c in A.items():
        sign = 1; new = []
        for g in m:
            if g[0] == 'e' and g[1] == 1: sign = -sign; new.append(g)
            elif g[0] == 'h': new.append(('h', 3 - g[1], g[2]))
            else: new.append(g)
        idx = sorted(range(len(new)), key=lambda k: new[k])
        key = tuple(new[k] for k in idx)
        out[key] = out.get(key, 0) + sign * perm_sign(idx) * c
    return {k: v for k, v in out.items() if v != 0}

def part2():
    ok = True
    r = lambda: sp.Rational(rng.randint(-30, 30), rng.randint(1, 7))
    L = {i: (r(), r()) for i in range(1, 7)}; Lt = {i: (r(), r()) for i in range(1, 7)}  # generic, no momentum conservation needed
    ang_ = lambda i, j: L[i][0] * L[j][1] - L[i][1] * L[j][0]
    sq_ = lambda i, j: Lt[i][0] * Lt[j][1] - Lt[i][1] * Lt[j][0]
    for T in CH:
        U, Gh1, Gm1 = U_T(T, ang_, sq_)
        rinv = R(U) == U and len(U) > 0
        qbar = all(sum(Lt[i][al] * deriv(Gh1, ('e', 1, i)).get((), 0) for i in range(1, 7)) == 0 for al in range(2))
        hqbar = all(sum(L[i][al] * deriv(Gm1, ('h', 1, i)).get((), 0) for i in range(1, 7)) == 0 for al in range(2))
        print(f'  T {T}: R U_T = U_T {rinv} ({len(U)} monomials); Qbar Gammahat_T = 0 {qbar}; hatQbar Gamma_T = 0 {hqbar}')
        ok &= rinv and qbar and hqbar
    return ok

def part3():
    ok = True
    for T in CH:
        phi, phib = U_projections(T, ang, sq)
        q, rem = sp.div(sp.Poly(sp.expand(phib - phi), *X), sp.Poly(s3(T), *X))
        print(f'  T {T}: PP(U_T) mod s_T == 0: {rem.is_zero}')
        ok &= rem.is_zero
    return ok

if __name__ == '__main__':
    print('(1) local geometry at the locus'); a = part1()
    print('(2) R-invariance and supersymmetry of U_T, all six channels'); b = part2()
    print('(3) s_T divides PP(U_T) in the chart polynomial ring'); c = part3()
    print('LEMMA CHECKS', 'PASS' if (a and b and c) else 'FAIL')
