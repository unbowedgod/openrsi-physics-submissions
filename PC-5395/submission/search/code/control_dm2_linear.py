"""R2 control: the 2-step double-Markov search must never declare an entropic (linear) ray infeasible."""
import json, random, time
from pm import *
from ext import *
from dmlp import dm_instances, nontrivial, build_rows
R = load_rays(); sa = sorted(int(k) for k in json.load(open('../dl/rays154_ingleton.json')))
und = {277,373,421,590,879,910,918,940,1138,1185,1198,333,419,612,874,1313}
lin = [k for k in sa if k not in und]
random.seed(5395); sample = random.sample(lin, 12)
tot = 0; bad = []
for k in sample:
    h = vec_to_h(R[k]); t0 = time.time(); n2 = 0
    for x in [x for x in dm_instances(h) if nontrivial(h, x)][:12]:
        m, rows = build_rows(h, [x]); S = System(m, rows)
        Z = S.forced_zero_elementals()
        cands = [c for c in dm_candidates(Z, m, lambda A, Y: not ci_zero(Z, A, Y, 0, m)) if (c[0]|c[1]|c[2]|c[3]) >> 5 & 1]
        for c in cands:
            n2 += 1
            if S.lp(extra=w_rows(c, m), m=m + 1).status != 0: bad.append((k, x, c))
    tot += n2
    print('linear type', k, '2-step instances', n2, 'bad so far', len(bad), '%.0fs' % (time.time() - t0), flush=True)
print('TOTAL 2-step instances on linear types:', tot, 'infeasible:', len(bad), bad[:3])
