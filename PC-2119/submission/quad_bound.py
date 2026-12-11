"""Quadratic (AM-GM) bound: sum_Q g_Q a_Q b_Q <= 1/2 sum_Q |g_Q| (a_Q^2 + b_Q^2) <= beta(|g|),
beta(w) = max_psi sum_Q w_Q <psi|Q|psi>^2 = max_psi <psi⊗psi| sum_Q w_Q Q⊗Q |psi⊗psi> <= lambda_max of sum w_Q Q⊗Q on Sym^2."""
import json, numpy as np
from pauli import paulis, kron_all, rand_pure
PS = paulis(2); d = 4
Psym = np.zeros((d*d, d*d))
for i in range(d):
    for j in range(d):
        Psym[i*d+j, i*d+j] += .5; Psym[i*d+j, j*d+i] += .5
w_, V = np.linalg.eigh(Psym); Bsym = V[:, w_ > .5]            # basis of Sym^2
for r in json.load(open('facets_L2.json')):
    w = np.abs(np.array(r['g'], float))
    M = sum(wq * kron_all([Q, Q]) for wq, Q in zip(w, PS) if wq)
    lam = np.linalg.eigvalsh(Bsym.conj().T @ M @ Bsym)[-1]
    print(f"orbit {r['orbit_size']:5d} h={r['h']}: beta(|g|) <= lambda_max^Sym = {lam - w[0]:.9f}")
