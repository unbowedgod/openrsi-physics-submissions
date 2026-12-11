import sys, time
from pm import *
from dmlp import *
R = load_rays()
ks = [int(a) for a in sys.argv[1:]] or [333, 419, 612, 1313]
for k in ks:
    h = vec_to_h(R[k])
    insts = [x for x in dm_instances(h) if nontrivial(h, x)]
    t0 = time.time(); hits = []
    for x in insts:
        st, *_ = feasible(h, [x])
        if st == 2: hits.append(x)
    print(k, 'nontrivial DM instances', len(insts), 'single-W infeasible:', len(hits),
          [tuple(name(s) for s in x) for x in hits[:6]], '%.1fs' % (time.time() - t0), flush=True)
