import sys, time
from pm import *
from copylp import primal_feasible
R = load_rays()
targets = [int(x) for x in sys.argv[1:]] or [333,419,612,874,1313]
for k in targets:
    h = vec_to_h(R[k])
    res = {}
    t0=time.time()
    for L in range(1, 31):  # proper nonempty L (|L| from 1..4)
        res[L] = primal_feasible(h, L)
    inf = [name(L) for L, s in res.items() if s == 2]
    other = [name(L) for L, s in res.items() if s not in (0, 2)]
    print(k, 'infeasible at L =', inf, 'other', other, '%.1fs' % (time.time()-t0), flush=True)
