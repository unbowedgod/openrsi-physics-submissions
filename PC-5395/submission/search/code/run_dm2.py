import sys, time
from pm import *
from ext import *
from dmlp import dm_instances, nontrivial, build_rows
R = load_rays()
k = int(sys.argv[1]); h = vec_to_h(R[k])
first = [x for x in dm_instances(h) if nontrivial(h, x)]
LBL = '12345WV'
seen = 0
for x in first:
    m, rows = build_rows(h, [x])  # m = 6
    S = System(m, rows)
    t0 = time.time()
    Z = S.forced_zero_elementals()
    cands = [c for c in dm_candidates(Z, m, lambda A, Y: not ci_zero(Z, A, Y, 0, m))
             if (c[0] | c[1] | c[2] | c[3]) >> 5 & 1]  # must involve W
    hit = None
    for c in cands:
        if S.lp(extra=w_rows(c, m), m=m + 1).status == 2:
            hit = c; break
    print(k, 'W1=', tuple(name(s) for s in x), 'forcedZ', len(Z), 'new DM cands w/ W', len(cands),
          'HIT ' + str(tuple(name(s, LBL) for s in hit)) if hit else '-', '%.0fs' % (time.time() - t0), flush=True)
