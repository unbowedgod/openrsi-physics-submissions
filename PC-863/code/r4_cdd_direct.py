"""R4 (review): cdd-only re-check of one large non-positivity class (index into the sorted non-positivity
classes of adm_state.json), same method as r2_closure.py with every class sent to cdd (all ridges by exact cdd-gmp double
description, reduced by the exact stabilizer), plus two extra guards:
  * every rotated neighbour is checked to be a facet (exact affine rank 47 of its tight set);
  * every neighbour slack is < 256 before canonicalisation (canon2244 casts to uint8).
Writes r4cdd/<idx>.json. Run from replay_work/ after replay.py: python ../code/r4_cdd_direct.py <idx>"""
import sys, os, json, time, hashlib, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from subrun import *
from canon2244 import canon, stabilizer_fast, apply
from bellpoly import rank_exact
idx = int(sys.argv[1])
st = json.load(open('adm_state.json'))
known = set(st['classes'].keys())
cls = sorted([(c['tight'], k) for k, c in st['classes'].items() if c['tight'] != 240])
tight, k = cls[idx]; c = st['classes'][k]
S = np.array(c['S'], dtype=object)
t0 = time.time()
print(json.dumps(dict(idx=idx, cls=k[:10], tight=tight, start=time.strftime('%Y-%m-%d %H:%M:%S'), pid=os.getpid())), flush=True)
IDXT = np.arange(256).reshape(4, 4, 4, 4)
rs, _ = ridges_cdd(S)
t_cdd = time.time() - t0
print(json.dumps(dict(cdd_done=True, ridges=len(rs), secs=round(t_cdd, 1))), flush=True)
gams = [apply(IDXT, g).ravel() for g in stabilizer_fast(S)]
seen = set(); srs = []
for r in rs:
    tset = frozenset(i for i in range(NV) if S[i] == 0 and r[i] == 0)
    if tset in seen: continue
    srs.append(r)
    for gam in gams: seen.add(frozenset(int(gam[i]) for i in tset))
nbr = set(); unknown = 0; maxslack = 0; nonfacet = 0
for sr in srs:
    G = rotate(S, sr); assert min(G) >= 0
    maxslack = max(maxslack, int(max(G)))
    assert max(G) < 256, 'slack >= 256: canon2244 would wrap'
    T = [i for i in range(NV) if G[i] == 0]
    if rank_exact([[1] + list(map(int, VCG[i])) for i in T]) - 1 != D - 1: nonfacet += 1
    cf, _ = canon(G); kk = hashlib.sha1(cf).hexdigest()
    nbr.add(kk[:10]); unknown += kk not in known
r1 = sorted(c.get('neighbour_classes', []))
res = dict(idx=idx, cls=k[:10], tight=tight, method=f'cdd ({len(rs)} ridges, {len(srs)} stabilizer orbits)',
           ridges=len(rs), stabilizer_orbits=len(srs), r1_panda_ridge_classes=c.get('ridge_classes'),
           neighbour_classes=sorted(nbr), unknown_neighbours=unknown, nonfacet_neighbours=nonfacet, max_neighbour_slack=maxslack,
           r1_neighbour_classes=r1, same_as_r1=sorted(nbr) == r1, cdd_secs=round(t_cdd, 1), secs=round(time.time() - t0, 1))
os.makedirs('r4cdd', exist_ok=True)
json.dump(res, open(f'r4cdd/{idx:02d}.json', 'w'), indent=1)
print(json.dumps({k2: v for k2, v in res.items() if 'neighbour_classes' not in k2}), flush=True)
