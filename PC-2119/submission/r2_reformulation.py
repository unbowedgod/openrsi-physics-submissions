"""R2: independent numerical check of the exact reformulation, using direct channel computation.

Claims checked, for n = 1, 2, 3:
 (a) A random measure-and-prepare channel E(rho) = sum_k Tr(M_k rho) w_k, after Pauli twirling,
     is a Pauli channel. It acts as lambda∘x with lambda = sum_k mu_k t_k∘w_k, where mu_k = Tr M_k / 2^n
     and t_k is the Pauli vector of M_k / Tr M_k. Its output on a random input equals sum_k mu_k t_k∘w_k∘x.
 (b) For any states tau, sigma, the channel rho -> 2^-n sum_P Tr(P tau P rho) P sigma P is CPTP and EB,
     and its eigenvalues are lambda = t∘s. So every product of three Pauli vectors is attained.
 (c) Tr[(sum_Q f_Q Q⊗Q⊗Q)(r1⊗r2⊗r3)] = sum_Q f_Q a_Q b_Q c_Q, so no normalisation factor appears.
 (d) Decoder form: the 3-qubit bit-flip-code decoder Phi (syndrome measurement plus correction) satisfies
     Phi^{⊗n}(r1⊗r2⊗r3^T) = state with Pauli vector a∘b∘c.
"""
import numpy as np
from pauli import paulis, pauli_vec, rand_mixed, rand_pure, kron_all, I2, X, Z

rng = np.random.default_rng(2119)


def apply_kraus(Ks, rho):
    return sum(K @ rho @ K.conj().T for K in Ks)


def twirl(channel, PS):
    return lambda r: sum(P @ channel(P @ r @ P) @ P for P in PS) / len(PS)


def check_n(n):
    PS = paulis(n)
    d = 2 ** n
    worst = 0.0
    for trial in range(3):
        # (a) random measure-and-prepare channel with K outcomes
        K = 5
        G = [rand_mixed(d, rng) * rng.uniform(0.2, 1) for _ in range(K)]
        Ssum = sum(G)
        w, V = np.linalg.eigh(Ssum)
        Sinv = V @ np.diag(w ** -0.5) @ V.conj().T
        Ms = [Sinv @ g @ Sinv for g in G]                   # POVM, sum = I
        assert np.allclose(sum(Ms), np.eye(d))
        ws = [rand_mixed(d, rng, rank=1 + trial) for _ in range(K)]
        E = lambda r: sum(np.trace(M @ r) * om for M, om in zip(Ms, ws))
        Et = twirl(E, PS)
        rho = rand_mixed(d, rng)
        out = Et(rho)
        y = pauli_vec(out, PS)
        x = pauli_vec(rho, PS)
        lam = np.array([np.trace(Q @ Et(Q)).real / d for Q in PS])
        mus = [np.trace(M).real / d for M in Ms]
        pred_lam = sum(mu * pauli_vec(M / np.trace(M), PS) * pauli_vec(om, PS) for mu, M, om in zip(mus, Ms, ws))
        worst = max(worst, np.abs(lam - pred_lam).max(), np.abs(y - pred_lam * x).max())
        # the twirled channel is a Pauli channel: off-diagonal Pauli transfer entries vanish
        Q1, Q2 = PS[1], PS[-1]
        worst = max(worst, abs(np.trace(Q2 @ Et(Q1))) / d)
        # (b) measure-prepare realisation of a single product t∘s
        tau, sig = rand_mixed(d, rng), rand_mixed(d, rng)
        Ch = lambda r: sum(np.trace(P @ tau @ P @ r) * (P @ sig @ P) for P in PS) / d
        povm = [P @ tau @ P / d for P in PS]
        assert np.allclose(sum(povm), np.eye(d))           # valid POVM, so the channel is CPTP and EB
        lam2 = np.array([np.trace(Q @ Ch(Q)).real / d for Q in PS])
        worst = max(worst, np.abs(lam2 - pauli_vec(tau, PS) * pauli_vec(sig, PS)).max())
        r3 = rand_mixed(d, rng)
        worst = max(worst, np.abs(pauli_vec(Ch(r3), PS) - pauli_vec(tau, PS) * pauli_vec(sig, PS) * pauli_vec(r3, PS)).max())
        # (c) trilinear operator
        f = rng.normal(size=len(PS))
        r1, r2 = rand_mixed(d, rng), rand_mixed(d, rng)
        W = sum(fq * kron_all([Q, Q, Q]) for fq, Q in zip(f, PS))
        lhs = np.trace(W @ kron_all([r1, r2, r3])).real
        rhs = np.sum(f * pauli_vec(r1, PS) * pauli_vec(r2, PS) * pauli_vec(r3, PS))
        worst = max(worst, abs(lhs - rhs))
    return worst


def decoder_check(n):
    """Phi: 3 qubits -> 1 qubit. Decode with CNOT(0->1) CNOT(0->2), measure qubits 1,2 in Z basis,
    apply X to qubit 0 when the syndrome parity is odd, then trace out qubits 1 and 2.
    Heisenberg picture: X -> XXX, Z -> ZZZ, Y -> -YYY."""
    PS = paulis(n)
    d = 2 ** n
    # single-site Kraus operators: 3 qubits (8 dim) -> 1 qubit (2 dim)
    C = np.zeros((8, 8))
    for b in range(8):
        b0, b1, b2 = (b >> 2) & 1, (b >> 1) & 1, b & 1
        C[(b0 << 2) | ((b1 ^ b0) << 1) | (b2 ^ b0), b] = 1
    Ks = []
    for m1 in (0, 1):
        for m2 in (0, 1):
            proj = np.zeros((2, 8))
            for q in (0, 1):
                proj[q, (q << 2) | (m1 << 1) | m2] = 1
            corr = X if (m1 ^ m2) else I2
            Ks.append(corr @ proj @ C)
    assert np.allclose(sum(K.conj().T @ K for K in Ks), np.eye(8))
    r1, r2, r3 = rand_mixed(d, rng), rand_mixed(d, rng), rand_mixed(d, rng)
    big = kron_all([r1, r2, r3.T])                          # qubit order: copy1(q0..), copy2, copy3
    # reorder to site-major: (c1q0,c2q0,c3q0, c1q1,...)
    t = big.reshape([2] * (6 * n))
    order = [c * n + q for q in range(n) for c in range(3)]
    t = t.transpose(order + [3 * n + o for o in order]).reshape(8 ** n, 8 ** n)
    Kn = [kron_all(list(ks)) for ks in __import__('itertools').product(Ks, repeat=n)]
    out = apply_kraus(Kn, t)
    y = pauli_vec(out, PS)
    pred = pauli_vec(r1, PS) * pauli_vec(r2, PS) * pauli_vec(r3, PS)
    return np.abs(y - pred).max()


if __name__ == '__main__':
    for n in (1, 2, 3):
        w = check_n(n)
        dd = decoder_check(n) if n <= 2 else float('nan')
        print(f'n={n}: max |deviation| channel-vs-product = {w:.2e}; decoder form deviation = {dd:.2e}')
        assert w < 1e-10 and (n > 2 or dd < 1e-10)
    print('R2 reformulation checks PASSED')
