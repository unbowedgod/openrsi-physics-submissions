"""n = 3 obstruction: an explicit EB Pauli channel lambda = a∘b (a, b pure 3-qubit states with Gaussian-rational
amplitudes) that is NOT in K_3 = conv(L_3 ∪ {e_I ± e_Q}), and hence not in L_3. This means it is not a mixture of
Pauli-corrected stabilizer dephasings, and it has no measure-and-prepare form with stabilizer-state preparations.

  python exact_n3.py build   -> finds a rational witness g (float LP once) and writes cert_n3.json
  python exact_n3.py verify  -> exact replay from cert_n3.json, no floating point
Certificate: g.v <= 1 for all 1080 characters v of Lagrangian groups (L_3 vertices), |g_Q| <= 1 for all Q != I
(the e_I ± e_Q points), and g.lambda > 1, all in exact rational arithmetic.
"""
import json, sys
from fractions import Fraction as F
import exact_core as E

n = 3
LAB = E.labels(n)


def lam_of(v1, v2):
    a, b = E.pauli_vector(v1, n), E.pauli_vector(v2, n)
    return {P: a[P] * b[P] for P in LAB}, a, b


def verify(cert):
    v1 = [(F(re), F(im)) for re, im in cert['state_a']]
    v2 = [(F(re), F(im)) for re, im in cert['state_b']]
    g = {P: F(x) for P, x in cert['g'].items()}
    lam, a, b = lam_of(v1, v2)
    assert a['I' * n] == 1 and b['I' * n] == 1
    Lch = E.lagrangian_characters(n)
    assert len(Lch) == 1080
    worst_L = max(sum(g.get(P, 0) * chi[P] for P in chi if P != 'I' * n) for chi in Lch)
    worst_e = max(abs(x) for P, x in g.items() if P != 'I' * n)
    val = sum(g.get(P, 0) * lam[P] for P in LAB if P != 'I' * n)
    print(f'max_v g.v over L_3 vertices = {worst_L} ; max |g_Q| = {worst_e}')
    print(f'g.lambda = {val} = {float(val):.10f}')
    ok = worst_L <= 1 and worst_e <= 1 and val > 1
    print('RESULT: lambda = a∘b ∈ EB_3 is outside K_3 ⊇ L_3' if ok else 'RESULT: certificate FAILED')
    return ok, val


def build():
    import numpy as np
    from scipy.optimize import linprog
    st = np.load('searchK_n3_seed3.npy')
    D = 1000
    vs = [[(F(round(z.real * D), D), F(round(z.imag * D), D)) for z in s] for s in st]
    lam, a, b = lam_of(vs[0], vs[1])
    Lch = E.lagrangian_characters(n)
    rows = [[chi.get(P, 0) for P in LAB[1:]] for chi in Lch]
    for q in range(len(LAB) - 1):
        for sg in (1, -1):
            r = [0] * (len(LAB) - 1); r[q] = sg; rows.append(r)
    V = np.array(rows, float)
    target = np.array([float(lam[P]) for P in LAB[1:]])
    res = linprog(np.ones(len(V)), A_eq=V.T, b_eq=target, bounds=(0, None), method='highs')
    print('float K_3 gauge of rationalised lambda:', res.fun)
    g = res.eqlin.marginals
    G = 10 ** 4
    gq = {P: F(round(x * G), G) for P, x in zip(LAB[1:], g)}
    m = max(max(sum(gq[P] * chi[P] for P in chi if P != 'I' * n) for chi in Lch), max(abs(x) for x in gq.values()))
    gq = {P: x / m for P, x in gq.items() if x}
    cert = {'state_a': [[str(re), str(im)] for re, im in vs[0]], 'state_b': [[str(re), str(im)] for re, im in vs[1]],
            'g': {P: str(x) for P, x in gq.items()},
            'note': 'unnormalised Gaussian-rational amplitudes, basis order |q0 q1 q2>, qubit 0 most significant; '
                    'Pauli expectation = <v|Q|v>/<v|v>'}
    json.dump(cert, open('cert_n3.json', 'w'), indent=1)
    return verify(cert)


if __name__ == '__main__':
    if sys.argv[1] == 'build':
        build()
    else:
        ok, _ = verify(json.load(open('cert_n3.json')))
        sys.exit(0 if ok else 1)
