"""Pauli / Clifford / stabilizer machinery for PC-2119.

Convention: Pauli index k in [0,4^n) <-> label string over 'IXYZ' (qubit 0 = most significant).
Pauli vector of a state: x_Q = Tr(rho Q), so x_I = 1 and rho = 2^-n sum_Q x_Q Q.
"""
import itertools, os
import numpy as np

I2 = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
P1 = {'I': I2, 'X': X, 'Y': Y, 'Z': Z}


def labels(n):
    return [''.join(t) for t in itertools.product('IXYZ', repeat=n)]


def kron_all(ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def paulis(n):
    return [kron_all([P1[c] for c in lab]) for lab in labels(n)]


def pauli_vec(rho, PS):
    return np.array([np.trace(rho @ Q).real for Q in PS])


def from_pauli_vec(x, PS):
    d = PS[0].shape[0]
    return sum(xq * Q for xq, Q in zip(x, PS)) / d


def gate_perm(U, PS):
    """Clifford U -> (perm, sign) with U Q_k U^dag = sign[k] Q_perm[k]."""
    n4 = len(PS)
    d = PS[0].shape[0]
    perm = np.zeros(n4, dtype=int)
    sign = np.zeros(n4, dtype=int)
    for k, Q in enumerate(PS):
        R = U @ Q @ U.conj().T
        coeffs = np.array([np.trace(P.conj().T @ R) / d for P in PS])
        j = int(np.argmax(np.abs(coeffs)))
        c = coeffs[j]
        assert abs(abs(c) - 1) < 1e-9 and abs(c.imag) < 1e-9, (k, c)
        perm[k] = j
        sign[k] = int(round(c.real))
    return perm, sign


def clifford_generators(n):
    """Signed-permutation actions of H_i, S_i, CNOT_ij on Pauli indices."""
    PS = paulis(n)
    H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
    S = np.diag([1, 1j])
    gens = []
    for i in range(n):
        for g in (H, S):
            gens.append(kron_all([g if q == i else I2 for q in range(n)]))
    for i in range(n):
        for j in range(n):
            if i != j:
                d = 2 ** n
                U = np.zeros((d, d), dtype=complex)
                for b in range(d):
                    bits = [(b >> (n - 1 - q)) & 1 for q in range(n)]
                    if bits[i]:
                        bits[j] ^= 1
                    b2 = sum(bit << (n - 1 - q) for q, bit in enumerate(bits))
                    U[b2, b] = 1
                gens.append(U)
    # Pauli X_i and Z_i (sign flips only)
    for i in range(n):
        for g in (X, Z):
            gens.append(kron_all([g if q == i else I2 for q in range(n)]))
    return [gate_perm(U, PS) for U in gens]


def act(ps, v):
    """Apply signed permutation (perm, sign) to a Pauli-indexed vector v: (g.v)[perm[k]] = sign[k] v[k]."""
    perm, sign = ps
    out = np.empty_like(v)
    out[perm] = sign * v
    return out


def stabilizer_vectors(n):
    """All pure stabilizer states as integer Pauli vectors (orbit of |0..0>)."""
    labs = labels(n)
    v0 = np.array([1 if set(l) <= {'I', 'Z'} else 0 for l in labs], dtype=int)
    gens = clifford_generators(n)
    seen = {tuple(v0)}
    frontier = [v0]
    while frontier:
        nxt = []
        for v in frontier:
            for g in gens:
                w = act(g, v)
                t = tuple(w)
                if t not in seen:
                    seen.add(t)
                    nxt.append(w)
        frontier = nxt
    return np.array(sorted(seen), dtype=int)


def rand_pure(d, rng):
    v = rng.normal(size=d) + 1j * rng.normal(size=d)
    return v / np.linalg.norm(v)


def rand_mixed(d, rng, rank=None):
    rank = rank or d
    G = rng.normal(size=(d, rank)) + 1j * rng.normal(size=(d, rank))
    r = G @ G.conj().T
    return r / np.trace(r).real


if __name__ == '__main__':
    for n, expect in ((1, 6), (2, 60), (3, 1080)):
        S = stabilizer_vectors(n)
        assert len(S) == expect, (n, len(S))
        PS = paulis(n)
        # each vector is a valid pure state: rho^2 = rho
        for s in S[:: max(1, len(S) // 50)]:
            r = from_pauli_vec(s, PS)
            assert np.allclose(r @ r, r)
        print(n, len(S), 'stabilizer states OK')
