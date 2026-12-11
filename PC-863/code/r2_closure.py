"""R2 closure re-check for one class (by index into the non-positivity classes of adm_state.json).
tight <= CDDMAX: all ridges by exact cdd (gmp) double description, reduced by the exact stabilizer.
else: PANDA sub-run with a different random set of stabilizer generators and --integer-type=safe.
Neighbours are canonicalised and compared with the 34 known classes. Writes r2/<idx>.json."""
import sys, os, json, time, hashlib, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import subrun
from subrun import *
from canon2244 import canon, stabilizer_fast, apply
CDDMAX = 112
idx = int(sys.argv[1])
st = json.load(open('adm_state.json'))
known = set(st['classes'].keys())
cls = sorted([(c['tight'], k) for k, c in st['classes'].items() if c['tight'] != 240])
tight, k = cls[idx]; c = st['classes'][k]
S = np.array(c['S'], dtype=object)
t0 = time.time()
if tight <= CDDMAX:
    IDXT = np.arange(256).reshape(4, 4, 4, 4)
    rs, _ = ridges_cdd(S)
    gams = [apply(IDXT, g).ravel() for g in stabilizer_fast(S)]
    seen = set(); srs = []
    for r in rs:
        tset = frozenset(i for i in range(NV) if S[i] == 0 and r[i] == 0)
        if tset in seen: continue
        srs.append(r)
        for gam in gams: seen.add(frozenset(int(gam[i]) for i in tset))
    method = f'cdd ({len(rs)} ridges, {len(srs)} stabilizer orbits)'
else:
    rng = np.random.default_rng(1000 + idx)
    os.makedirs('r2', exist_ok=True)
    path = f'r2/{k[:10]}.panda'
    write_panda(S, path, rng, ngen=8)
    out = run_panda(path, threads=2, extra='-i safe')
    open(path[:-6] + '.out', 'w').write(out)
    ineqs = parse_ineqs(out)
    assert ineqs and 'Exception' not in out, out[-300:]
    srs = [[d - int(np.dot(cc, V64[i])) for i in range(NV)] for cc, d in ineqs]
    method = f'panda -i safe ({len(srs)} ridge classes)'
nbr = set(); unknown = 0
for sr in srs:
    G = rotate(S, sr); assert min(G) >= 0
    cf, _ = canon(G); kk = hashlib.sha1(cf).hexdigest()
    nbr.add(kk[:10]); unknown += kk not in known
res = dict(idx=idx, cls=k[:10], tight=tight, method=method, neighbour_classes=sorted(nbr), unknown_neighbours=unknown,
           r1_neighbour_classes=c.get('neighbour_classes'), same_as_r1=sorted(nbr) == sorted(c.get('neighbour_classes', [])), secs=round(time.time() - t0, 1))
os.makedirs('r2', exist_ok=True)
json.dump(res, open(f'r2/{idx:02d}.json', 'w'), indent=1)
print(json.dumps({k2: v for k2, v in res.items() if 'neighbour_classes' not in k2}), flush=True)
