"""Self-check: MPO energy == brute-force sum of complex Pauli-string expectations on a random small-D MPS
(with gates), and == direct statevector check of C^dag H C on a 4-site toy via the same string machinery."""
import numpy as np, p21

rng = np.random.default_rng(1)
gates = [("CX", (1, 0)), ("CZ", (1, 0)), ("H", (1,)), ("CX", (142, 143)), ("CZ", (143, 142)), ("H", (142,)),
         ("S", (50,)), ("CX", (50, 51)), ("SWAP", (60, 73))]
order = list(rng.permutation(p21.N))
D = 3
dims = [1] + [D] * (p21.N - 1) + [1]
A = [rng.standard_normal((dims[k], 2, dims[k + 1])) for k in range(p21.N)]
S = p21.hamiltonian_strings(gates)
W, wmax, nt = p21.build_mpo(S, order)
E_mpo, nrm = p21.energy(A, W)

pos = {s: k for k, s in enumerate(order)}
def expval(ops):  # complex transfer
    v = np.ones((1, 1), complex)
    for k in range(p21.N):
        o = ops.get(k, "I")
        v = np.einsum("ab,asc,st,btd->cd", v, A[k], p21.P[o], A[k])
    return v[0, 0]
E_bf = sum(c * expval({pos[s]: o for s, o in key}) for key, c in S.items()) / nrm
print("E_mpo", E_mpo, "E_bf", E_bf, "wmax", wmax, "nterms", nt)
assert abs(E_mpo - E_bf.real) < 1e-9 * max(1, abs(E_bf)) and abs(E_bf.imag) < 1e-9

# gate convention check on 2 qubits: C^dag (XX+YY+ZZ) C via strings vs matrices
for g in [[("CX", (0, 1))], [("CX", (1, 0)), ("CZ", (1, 0)), ("H", (1,))], [("S", (0,)), ("CX", (0, 1))]]:
    Hm = sum(np.kron(p21.P[a], p21.P[a]) for a in "XYZ")
    C = np.eye(4, dtype=complex)
    for name, qs in g:
        if len(qs) == 1:
            m = p21.G1[name]; M = np.kron(m, np.eye(2)) if qs[0] == 0 else np.kron(np.eye(2), m)
        else:
            m = p21.G2[name]; M = m if qs == (0, 1) else p21.G2["SWAP"] @ m @ p21.G2["SWAP"]
        C = M @ C
    ref = C.conj().T @ Hm @ C
    Sg = p21.hamiltonian_strings(g, bonds=[(0, 1)])
    got = sum(c * np.kron(p21.P[dict(k).get(0, "I")], p21.P[dict(k).get(1, "I")]) for k, c in Sg.items())
    assert np.allclose(ref, got), g
print("selftest OK")
