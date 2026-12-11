"""PPT relaxation of  max_{r1,r2,r3} sum_Q f_Q a_Q b_Q c_Q = max Tr[W (r1⊗r2⊗r3)], W = sum_Q f_Q Q⊗Q⊗Q.

Relaxation: rho >= 0, Tr rho = 1, rho^{T_A}, rho^{T_B}, rho^{T_C} >= 0 (three parties of n qubits).
Usage: python sdp_ppt.py n facets.json
"""
import json, sys, time
import numpy as np
import cvxpy as cp
from pauli import paulis, kron_all


def W_op(f, PS):
    d = PS[0].shape[0]
    W = np.zeros((d ** 3, d ** 3), dtype=complex)
    for fq, Q in zip(f, PS):
        if fq:
            W += fq * kron_all([Q, Q, Q])
    return W


def ppt_value(W, d, solver='CLARABEL', cuts=(0, 1, 2)):
    D = d ** 3
    rho = cp.Variable((D, D), hermitian=True)
    cons = [rho >> 0, cp.real(cp.trace(rho)) == 1]
    for ax in cuts:
        cons.append(cp.partial_transpose(rho, dims=[d, d, d], axis=ax) >> 0)
    prob = cp.Problem(cp.Maximize(cp.real(cp.trace(W @ rho))), cons)
    prob.solve(solver=solver)
    return prob.value, rho.value, prob


def seesaw(W, d, rng, iters=200, starts=20):
    """Lower bound on max over product states (alternating eigenvector updates)."""
    best = -np.inf
    Wt = W.reshape([d] * 6)
    for _ in range(starts):
        vs = []
        for _k in range(3):
            v = rng.normal(size=d) + 1j * rng.normal(size=d)
            vs.append(v / np.linalg.norm(v))
        val = -np.inf
        for _it in range(iters):
            for k in range(3):
                o = [vs[j] for j in range(3) if j != k]
                # effective operator on party k
                if k == 0:
                    M = np.einsum('aijbkl,i,j,k,l->ab', Wt, o[0].conj(), o[1].conj(), o[0], o[1])
                elif k == 1:
                    M = np.einsum('iajkbl,i,j,k,l->ab', Wt, o[0].conj(), o[1].conj(), o[0], o[1])
                else:
                    M = np.einsum('ijaklb,i,j,k,l->ab', Wt, o[0].conj(), o[1].conj(), o[0], o[1])
                w, V = np.linalg.eigh((M + M.conj().T) / 2)
                vs[k] = V[:, -1]
                val = w[-1]
        best = max(best, val)
    return best


if __name__ == '__main__':
    n = int(sys.argv[1])
    reps = json.load(open(sys.argv[2]))
    PS = paulis(n)
    d = 2 ** n
    rng = np.random.default_rng(1)
    out = []
    for i, r in enumerate(reps):
        t0 = time.time()
        W = W_op(r['f'], PS)
        v, rho, prob = ppt_value(W, d)
        lb = seesaw(W, d, rng)
        print(f"orbit {i}: b={r['b']}  PPT bound={v:.8f}  seesaw lb={lb:.8f}  gap={v - r['b']:.2e}  ({time.time() - t0:.1f}s, {prob.status})", flush=True)
        out.append({'orbit': i, 'b': r['b'], 'ppt': v, 'seesaw': lb})
    json.dump(out, open(f'ppt_values_n{n}.json', 'w'), indent=1)
