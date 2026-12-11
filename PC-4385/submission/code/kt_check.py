"""R2 red-team: recompute the channel weights K_T = PP(U_T)/s_T on the collinear locus from scratch.

Explicit Grassmann extraction per flavour family (no use of 2610.02124's closed forms), on the spinor chart
of 2610.02124 App. B (eq. ambient), approaching a locus point along a random line xi = xi0 + e*d.
"""
import random, itertools, sympy as sp

e = sp.Symbol('e')
rng = random.Random(4385)

def perm_sign(seq):
    seq = list(seq); s = 1
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            if seq[i] > seq[j]: s = -s
    return s

def coef3(br, w, trip):
    """coefficient of eta_i eta_j eta_k (i<j<k) in (sum_{p<q} br(p,q) eta_p eta_q)(sum_r w_r eta_r)."""
    tot = 0
    for p, q in itertools.combinations(range(1, 7), 2):
        for r in range(1, 7):
            if sorted((p, q, r)) == list(trip):
                tot += perm_sign((p, q, r)) * br(p, q) * w[r]
    return tot

def kinematics(xi):
    lam = {1: (1, 0), 2: (0, 1), 3: (1, xi[0]), 4: (1, xi[1]), 5: (1, xi[2]), 6: (1, xi[3])}
    lt = {3: (1, 0), 4: (0, 1), 5: (xi[4], xi[5]), 6: (xi[6], xi[7])}
    lt[1] = tuple(-sum(lt[i][a] for i in range(3, 7)) for a in range(2))
    lt[2] = tuple(-sum(xi[i - 3] * lt[i][a] for i in range(3, 7)) for a in range(2))
    ang = lambda i, j: lam[i][0]*lam[j][1] - lam[i][1]*lam[j][0]
    sq = lambda i, j: lt[i][0]*lt[j][1] - lt[i][1]*lt[j][0]
    return lam, lt, ang, sq

def U_projections(T, ang, sq):
    a, b, c = T
    w = {r: 0 for r in range(1, 7)}; v = {r: 0 for r in range(1, 7)}
    # hat-Gamma_T(eta) = [ab] eta_c + [bc] eta_a + [ca] eta_b ;  Gamma_T(hat eta) = <ab> hat_c + <bc> hat_a + <ca> hat_b
    w[c] += sq(a, b); w[a] += sq(b, c); w[b] += sq(c, a)
    v[c] += ang(a, b); v[a] += ang(b, c); v[b] += ang(c, a)
    fam = lambda tr: (coef3(ang, w, tr[0]) * coef3(ang, w, tr[1]) * coef3(sq, v, tr[2]) * coef3(sq, v, tr[3]))
    phi = fam([(1, 2, 3), (1, 4, 6), (1, 3, 6), (1, 2, 4)])
    phibar = fam([(4, 5, 6), (2, 3, 5), (2, 4, 5), (3, 5, 6)])
    return phi, phibar

def locus_point():
    x3_, x5_, x6_ = [sp.Rational(rng.randint(-40, 40), rng.randint(1, 9)) for _ in range(3)]
    xi1 = x3_*(x6_ - x5_); xi2 = x3_*(x6_ - x5_)*x6_/(1 + x5_)
    return [xi1, xi2, x3_, xi1, x5_, x6_, 1, 0]

if __name__ == '__main__':
    expected = lambda X1, X2, X3: {(1,2,3): X2+X3, (2,3,4): -(X1+X2), (3,4,5): -(X2+X3),
                                    (1,3,4): X1+X3, (1,3,5): X1+X2, (1,4,6): -(X1+X3)}
    for trial in range(3):
        xi0 = locus_point()
        lam, lt, ang, sq = kinematics(xi0)
        s = lambda i, j: ang(i, j)*sq(i, j)
        # locus sanity: p6=p3, s123=s234=s345=0
        s3 = lambda i, j, k: s(i, j) + s(i, k) + s(j, k)
        assert lam[6] == lam[3] and lt[6] == lt[3] and s3(1,2,3) == 0 and s3(2,3,4) == 0 and s3(3,4,5) == 0
        X1, X2, X3 = s(2, 3), s(3, 4), s(5, 6)
        epsT = sq(1,2)*ang(2,3)*sq(3,4)*ang(4,1) - ang(1,2)*sq(2,3)*ang(3,4)*sq(4,1)
        d = [sp.Rational(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(8)]
        xi = [xi0[i] + e*d[i] for i in range(8)]
        _, _, ange, sqe = kinematics(xi)
        se = lambda i, j: sp.expand(ange(i, j)*sqe(i, j))
        exp_ = expected(X1, X2, X3)
        print(f'trial {trial}: x=({X1},{X2},{X3}) eps^2 check:', sp.simplify(epsT**2 + 4*X1*X2*X3*(X1+X2+X3)) == 0)
        for T in [(1,2,3), (2,3,4), (3,4,5), (1,3,4), (1,3,5), (1,4,6)]:
            phi, phib = U_projections(T, ange, sqe)
            sT = sp.expand(se(*T[:2]) + se(T[0], T[2]) + se(T[1], T[2]))
            K = sp.cancel(sp.expand(phib - phi) / sT).subs(e, 0)
            print('  T', T, 'K/(eps/2) =', sp.nsimplify(K / (epsT/2)), ' expected', exp_[T], ' match:', sp.simplify(K/(epsT/2) - exp_[T]) == 0)
