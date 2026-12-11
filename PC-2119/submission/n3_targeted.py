"""Start the conjecture search (test A) from the EB-but-not-in-L_3 pairs found by test B."""
import sys
import numpy as np
sys.argv = ['x', '3', '1', '0']
import n3_search as m
rng = np.random.default_rng(7)
ab = np.load('search_n3_seed1_B.npy')
lam = m.pv(ab[0]) * m.pv(ab[1])
gL, _ = m.gauge(m.L, lam)
print('start pair: gauge_L(a∘b) =', gL)
best = 0
for r in range(40):
    c = m.rand_pure(m.d, rng)
    states = [ab[0], ab[1], c]
    for it in range(40):
        v = np.prod([m.pv(s) for s in states], axis=0)
        val, g = m.gauge(m.S, v)
        # optimise c only for the first 5 rounds, then all three
        if it < 5:
            states[2] = m.top(np.einsum('k,kij->ij', g * lam, m.PSarr))
        else:
            states = m.improve(states, g, sweeps=10)
    v = np.prod([m.pv(s) for s in states], axis=0)
    val, g = m.gauge(m.S, v)
    best = max(best, val)
    print(f'restart {r}: gauge_STAB = {val:.12f}  best {best:.12f}', flush=True)
# max over c with lambda fixed, using many random c and only c-updates
bestc = 0
for r in range(200):
    c = m.rand_pure(m.d, rng)
    for it in range(30):
        v = lam * m.pv(c)
        val, g = m.gauge(m.S, v)
        c = m.top(np.einsum('k,kij->ij', g * lam, m.PSarr))
    bestc = max(bestc, m.gauge(m.S, lam * m.pv(c))[0])
print('lambda fixed, max over c of gauge_STAB =', bestc)
