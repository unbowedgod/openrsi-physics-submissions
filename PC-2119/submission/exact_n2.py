"""R3 exact replay: EB_2 = L_2 (every two-qubit entanglement-breaking Pauli channel is a convex mixture of
Pauli-corrected stabilizer dephasings). Corollary: Conjecture 4 holds for n = 2.

No floating point is used. The steps are:
 1. L_2 vertices = characters of the 15 Lagrangian label groups (exact_core). Cross-check: they equal {s∘t}.
 2. Facets of L_2 from cddlib in GMP rational arithmetic.
 3. For every facet g.lambda <= h, a certificate that it holds on EB_2 = conv{a∘b : a, b pure}:
    (CP/PPT row) h - g.lambda is literally 4^n p_P(lambda) or 4^n q_P(lambda) for some P. These are >= 0 for every
                 CP map whose Choi matrix has PSD partial transpose, so for every EB Pauli channel.
    (Sym^2)      the matrix h*1 - sum_Q |g_Q| Q⊗Q is PSD on Sym^2(C^4) (exact FLINT characteristic polynomial).
                 Then g.(a∘b) <= 1/2 sum|g_Q|(a_Q^2 + b_Q^2) = 1/2(<a⊗a|M|a⊗a> + <b⊗b|M|b⊗b>) <= h.
 4. L_2 ⊆ EB_2 holds because every vertex s∘t is realised by an EB channel (measure-and-prepare with stabilizer states).
"""
import itertools, json, sys
from fractions import Fraction as F
import flint
import cdd.gmp as cg
import exact_core as E

n = 2
LAB = E.labels(n)
N = len(LAB)
I0 = 'I' * n


def eps(P, Q):
    return -1 if E.anticommute(P, Q) else 1


def qq_matrix(Q):
    """Exact real matrix of Q⊗Q (entries in {0, +-1}) via the action on basis states."""
    d = 2 ** n
    Qm = {}
    for y in range(d):
        v = [(F(0), F(0))] * d
        v[y] = (F(1), F(0))
        w = E.apply_pauli(Q, v)
        for x in range(d):
            if w[x] != (F(0), F(0)):
                Qm[(x, y)] = w[x]                            # (re, im), one of 1, -1, i, -i
    M = {}
    for (x, y), (a, b) in Qm.items():
        for (x2, y2), (c, e) in Qm.items():
            re, im = a * c - b * e, a * e + b * c
            assert im == 0
            M[(x * d + x2, y * d + y2)] = re
    return M


def sym2_certificate(g, h):
    d = 2 ** n
    D = d * d
    M = [[F(0)] * D for _ in range(D)]
    for Q, gq in zip(LAB, g):
        if gq and Q != I0:
            for (r, c), v in qq_matrix(Q).items():
                M[r][c] += abs(gq) * v
    # rational basis of Sym^2: e_ii, e_ij + e_ji (i<j)
    basis = []
    for i in range(d):
        for j in range(i, d):
            col = [F(0)] * D
            col[i * d + j] += 1
            if i != j:
                col[j * d + i] += 1
            basis.append(col)
    k = len(basis)
    A = [[F(h) * (1 if r == c else 0) - M[r][c] for c in range(D)] for r in range(D)]
    B = [[sum(basis[a][r] * sum(A[r][c] * basis[b][c] for c in range(D) if basis[b][c]) for r in range(D) if basis[a][r])
          for b in range(k)] for a in range(k)]
    p = flint.fmpq_mat(k, k, [flint.fmpq(x.numerator, x.denominator) for row in B for x in row]).charpoly()  # det(tI - B)
    coeffs = [F(int(c.p), int(c.q)) for c in p.coeffs()]                     # low -> high degree
    # B is real symmetric, so p is real-rooted and monic of degree k. B >= 0  <=>  (-1)^k p(-t) = prod(t + r_i) has only
    # nonnegative coefficients  <=>  c_i (-1)^(k-i) >= 0 for all i.
    assert len(coeffs) == k + 1 and coeffs[-1] == 1
    return all(c * (-1) ** (k - i) >= 0 for i, c in enumerate(coeffs))


def main():
    S = E.stabilizer_states(n)
    Lch = E.lagrangian_characters(n)
    Lvec = {tuple(chi.get(P, 0) for P in LAB) for chi in Lch}
    st = {tuple(s[P] * t[P] if (P in s and P in t) else 0 for P in LAB)
          for s in S for t in S if set(s) == set(t)}
    assert Lvec == st and len(Lvec) == 60, 'L_2 vertex sets disagree'
    gens = cg.matrix_from_array([[1] + list(v[1:]) for v in sorted(Lvec)], rep_type=cg.RepType.GENERATOR)
    H = cg.copy_inequalities(cg.polyhedron_from_matrix(gens))
    assert not H.lin_set, 'L_2 must be full-dimensional so that its facets describe it completely'
    facets = []
    for r in H.array:                                      # r = [b, A]: b + A x >= 0  ->  g = -A, h = b
        fr = [F(x) for x in r]
        facets.append(([F(0)] + [-x for x in fr[1:]], fr[0]))
    print(f'L_2: 60 vertices, {len(facets)} facets (cddlib GMP)')
    # CP / PPT rows, normalised as  1 + sum_{Q != I} s_Q lambda_Q >= 0
    rows = set()
    for P in LAB:
        rows.add(tuple(eps(P, Q) for Q in LAB))
        rows.add(tuple(eps(P, Q) * E.theta(Q) for Q in LAB))
    n_row = n_sym = 0
    fails = []
    for g, h in facets:
        assert h > 0
        s = tuple([1] + [-x / h for x in g[1:]])         # h - g.l >= 0  <=>  1 + sum (-g/h) l >= 0
        if s in rows:
            n_row += 1
        elif sym2_certificate(g, h):
            n_sym += 1
        else:
            fails.append((g, h))
    print(f'certified by a single CP/PPT row: {n_row}; by the Sym^2 quadratic bound: {n_sym}; uncertified: {len(fails)}')
    ok = not fails and n_row + n_sym == len(facets)
    # tightness of every facet at some vertex of L_2 ⊆ EB_2 (sanity: facets are facets)
    for g, h in facets:
        assert max(sum(gq * v for gq, v in zip(g[1:], vec[1:])) for vec in Lvec) == h
    print('RESULT: EB_2 ⊆ L_2 (hence EB_2 = L_2)' if ok else 'RESULT: NOT certified')
    json.dump({'n_facets': len(facets), 'cp_ppt_rows': n_row, 'sym2': n_sym, 'uncertified': len(fails),
               'verified': ok}, open('exact_n2_result.json', 'w'), indent=1)
    return ok



def negative_controls():
    """The Sym^2 test must reject false bounds. For the 1152-type facet (h=2) it must reject h=2-1/100. For a CP row
    facet (h=1) it must reject h=1, since that bound needs the third-factor/positivity structure."""
    g = [F(0)] * N
    for P, c in {'IX': 1, 'XI': -1, 'XY': -1, 'XZ': 1, 'YI': 1, 'YY': -1, 'YZ': 1, 'ZI': 1, 'ZY': 1, 'ZZ': 1}.items():
        g[LAB.index(P)] = F(c)
    assert sym2_certificate(g, F(2)) and not sym2_certificate(g, F(199, 100))
    gcp = [F(0)] + [F(-eps('XZ', Q)) for Q in LAB[1:]]
    assert not sym2_certificate(gcp, F(1)) and sym2_certificate(gcp, F(3))
    print('negative controls passed')


if __name__ == '__main__':
    negative_controls()
    sys.exit(0 if main() else 1)
