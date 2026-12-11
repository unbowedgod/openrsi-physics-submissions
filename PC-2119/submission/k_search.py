"""Test C: is EB_n inside K_n = conv(L_n ∪ {e_I ± e_Q})? Every lambda in K_n maps D_n into STAB_n.
Usage: python k_search.py n restarts seed"""
import sys
import numpy as np
n, R, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
sys.argv = ['x', str(n), str(R), str(seed)]
import n3_search as m
N4 = 4 ** n
E = []
for q in range(1, N4):
    for sg in (1, -1):
        e = np.zeros(N4); e[0] = 1; e[q] = sg; E.append(e)
K = np.vstack([m.L, np.array(E)])
print('K vertices', len(K))
b, st = m.run(K, 2, 'C: a∘b in K')
print(f'RESULT n={n}: max gauge K (EB ⊆ K) = {b:.10f}')
np.save(f'searchK_n{n}_seed{seed}.npy', np.array(st))
