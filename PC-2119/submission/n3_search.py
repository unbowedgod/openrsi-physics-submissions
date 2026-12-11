"""Adversarial numerical search for n qubits (default n = 3).

 gauge_K(v) = min{ sum mu : sum_k mu_k V_k = v (non-identity coordinates), mu >= 0 }; v ∈ K iff gauge <= 1.
 (K = STAB_n or L_n; both contain the maximally mixed point 0 = e_I as an interior point.)
 Test A (the conjecture): y = a∘b∘c in STAB_n.
 Test B (the sufficient condition): lambda = a∘b in L_n = conv{s∘t : s,t stabilizer states with the same group}.
Each step solves an LP, takes the optimal dual witness g, and improves the states by eigenvector updates.
Usage: python n3_search.py n restarts seed
"""
import sys, time
import numpy as np
from scipy.optimize import linprog
from pauli import paulis, stabilizer_vectors, rand_pure

n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
RESTARTS = int(sys.argv[2]) if len(sys.argv) > 2 else 20
SEED = int(sys.argv[3]) if len(sys.argv) > 3 else 0
rng = np.random.default_rng(SEED)
PS = paulis(n)
d = 2 ** n
PSarr = np.array(PS)
S = stabilizer_vectors(n).astype(float)
supp = (S != 0)
Lv = {}
for i in range(len(S)):
    for j in range(len(S)):
        if (supp[i] == supp[j]).all():
            Lv[tuple((S[i] * S[j]).astype(int))] = 1
L = np.array(sorted(Lv), dtype=float)
print(f'n={n}: |STAB vertices|={len(S)}, |L vertices|={len(L)}', flush=True)


def gauge(Vtx, v):
    A = Vtx[:, 1:].T
    res = linprog(np.ones(len(Vtx)), A_eq=A, b_eq=v[1:], bounds=(0, None), method='highs')
    assert res.status == 0, res.message
    g = np.concatenate([[0.0], res.eqlin.marginals])     # dual: g.v <= 1 on vertices, g.v_target = gauge
    return res.fun, g


def pv(psi):
    return np.real(np.einsum('i,kij,j->k', psi.conj(), PSarr, psi))


def top(Hv):
    w, V = np.linalg.eigh(Hv)
    return V[:, -1]


def improve(states, g, sweeps=30):
    """Maximise g.(prod of Pauli vectors) over the states by coordinate-wise top eigenvectors."""
    states = list(states)
    m = len(states)
    for _ in range(sweeps):
        for k in range(m):
            coef = g.copy()
            for j in range(m):
                if j != k:
                    coef = coef * pv(states[j])
            states[k] = top(np.einsum('k,kij->ij', coef, PSarr))
    return states


def run(Vtx, m, label):
    best = 0
    best_states = None
    for r in range(RESTARTS):
        states = [rand_pure(d, rng) for _ in range(m)]
        val = 0
        for it in range(40):
            v = np.prod([pv(s) for s in states], axis=0)
            val, g = gauge(Vtx, v)
            states = improve(states, g)
            v2 = np.prod([pv(s) for s in states], axis=0)
            val2, _ = gauge(Vtx, v2)
            if val2 < val + 1e-10:
                break
        val = max(val, val2)
        if val > best:
            best, best_states = val, states
        print(f'  [{label}] restart {r}: gauge {val:.10f}  (best {best:.10f})', flush=True)
    return best, best_states


if __name__ == '__main__':
    t0 = time.time()
    bA, sA = run(S, 3, 'A: a∘b∘c in STAB')
    bB, sB = run(L, 2, 'B: a∘b in L')
    print(f'RESULT n={n}: max gauge STAB (conjecture) = {bA:.10f}; max gauge L (EB ⊆ L) = {bB:.10f}; {time.time() - t0:.0f}s')
    np.save(f'search_n{n}_seed{SEED}_B.npy', np.array(sB))
    np.save(f'search_n{n}_seed{SEED}_A.npy', np.array(sA))
