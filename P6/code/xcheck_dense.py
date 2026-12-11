"""R2: independent dense state-vector check of the twisted-M3 numbers (no codeword enumeration,
no use of Rall's rule except as the signs to test: the projected state must be nonzero and
invariant under M3^{(x)N}, which fails if the signs are wrong)."""
import os, sys, random, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from m3scan import load_magma, code_generators
from m3exact import accumulate_int, wht_int
from choi import m3_state_generators

I2 = np.eye(2, dtype=complex); X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1]).astype(complex)
P = {'I': I2, 'X': X, 'Y': Y, 'Z': Z}
# M3: X->Y->Z->X ; M3 = exp(-i pi/3 (X+Y+Z)/sqrt3)
n_ = np.array([1, 1, 1]) / math.sqrt(3)
M3 = math.cos(math.pi / 3) * I2 - 1j * math.sin(math.pi / 3) * (n_[0] * X + n_[1] * Y + n_[2] * Z)
assert np.allclose(M3 @ X @ M3.conj().T, Y) and np.allclose(M3 @ Y @ M3.conj().T, Z)

def apply1(psi, U, q, N):
    psi = psi.reshape([2] * N)
    psi = np.moveaxis(np.tensordot(U, psi, axes=([1], [N - 1 - q])), 0, N - 1 - q)
    return psi.reshape(-1)

def apply_pauli_string(psi, s, N):
    sgn = -1 if s[0] == '-' else 1
    body = s.lstrip('+-')
    out = psi.copy()
    for q, c in enumerate(body):
        if c != 'I':
            out = apply1(out, P[c], q, N)
    return sgn * out

def state_from_gens(gens, N, rng):
    psi = rng.normal(size=2 ** N) + 1j * rng.normal(size=2 ** N)
    for g in gens:
        psi = 0.5 * (psi + apply_pauli_string(psi, g, N))
    nrm = np.linalg.norm(psi)
    assert nrm > 1e-6
    return psi / nrm

rng = np.random.default_rng(7)
random.seed(7)
base = os.environ.get('P6_DB', 'data/munemasa/')
worst = 0
for L, trials in [(12, 4), (14, 6), (16, 4)]:
    codes = load_magma(os.path.join(base, f'{L}.magma'))
    for tr in range(trials):
        ci = random.randrange(len(codes)); N, rows = codes[ci]
        G = m3_state_generators(rows, N) if N <= 16 else None
        psi = state_from_gens(G, N, rng)
        # check stabilized and M3-invariant
        for g in G:
            assert np.allclose(apply_pauli_string(psi, g, N), psi)
        phi = psi.copy()
        for q in range(N):
            phi = apply1(phi, M3, q, N)
        ov = abs(np.vdot(psi, phi))
        assert abs(ov - 1) < 1e-9, ov
        j = random.randrange(N); n = N - 1
        K = random.randrange(1 << n)
        t = 1 / math.sqrt(7)
        inputs = [i for i in range(N) if i != j]
        phi = psi.copy()
        for b, i in enumerate(inputs):
            e = -1 if (K >> b) & 1 else 1
            A = I2 + e * t * (X + Y + Z)
            phi = apply1(phi, A, i, N)
        vals = {}
        for Q in 'IXYZ':
            vals[Q] = np.vdot(psi, apply1(phi, P[Q], j, N)).real
        dense_ratio = (abs(vals['X']) + abs(vals['Y']) + abs(vals['Z'])) / (3 * vals['I']) / t
        # exact integer pipeline
        gx, gz = code_generators(rows, N)
        h0 = np.zeros(1 << n, dtype=np.int64); h1 = np.zeros(1 << n, dtype=np.int64)
        accumulate_int(gx, gz, N, j, h0, h1); wht_int(h0); wht_int(h1)
        exact_ratio = 7 * abs(int(h1[K])) / int(h0[K])
        print(L, ci, j, bin(K), 'dense %.13f exact %.13f  XYZ/D %.6f %.6f %.6f' % (dense_ratio, exact_ratio, vals['X'] / vals['I'], vals['Y'] / vals['I'], vals['Z'] / vals['I']))
        worst = max(worst, abs(dense_ratio - exact_ratio))
print('max |dense-exact| =', worst)
