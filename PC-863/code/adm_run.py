"""Symmetric adjacency decomposition of L(2,2,4,4).
For each facet class representative F: PANDA sub-run on vert(F) with maps from Stab(F) gives ridge
classes (complete up to the generated subgroup); each ridge rep is rotated to the neighbouring facet,
which is canonicalised under the full group (canon2244). Terminates when every discovered class is
processed. State saved to adm_state.json after every class (resumable).
Usage: python adm_run.py [max_tight_to_process]"""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from subrun import *
from canon2244 import canon, GROUP_ORDER
STATE = 'adm_state.json'
limit = int(sys.argv[1]) if len(sys.argv) > 1 else 10**9
rng = np.random.default_rng(2244)
SMALL = 70
from canon2244 import stabilizer_fast, apply
IDXT = np.arange(256).reshape(4, 4, 4, 4)
def ridge_orbit_reps(S):
    rs, _ = ridges_cdd(S)
    gams = [apply(IDXT, g).ravel() for g in stabilizer_fast(S)]
    seen = set(); reps = []
    for r in rs:
        tset = frozenset(i for i in range(NV) if S[i] == 0 and r[i] == 0)
        if tset in seen: continue
        reps.append(r)
        for gam in gams:
            inv = np.empty(NV, dtype=np.int64); inv[gam] = np.arange(NV)
            seen.add(frozenset(int(inv[i]) for i in tset))
    return reps
import hashlib
def key(cf): return hashlib.sha1(cf).hexdigest()
if os.path.exists(STATE):
    st = json.load(open(STATE))
else:
    def ch_lift():
        s = []
        for fa, fb in strat:
            a = [int(fa[x] >= 2) for x in range(2)]; b = [int(fb[y] >= 2) for y in range(2)]
            val = sum((a[x] == 0 and b[y] == 0) * (1 if (x, y) != (1, 1) else -1) for x in range(2) for y in range(2)) - (a[0] == 0) - (b[0] == 0)
            s.append(-val)
        return [int(t) for t in s]
    S0 = ch_lift(); cf, stb = canon(np.array(S0))
    st = {'classes': {key(cf): dict(S=S0, tight=S0.count(0), maxslack=max(S0), orbit=GROUP_ORDER // stb, stab=stb, done=False, found_from=None)}, 'log': []}
def save(): json.dump(st, open(STATE + '.tmp', 'w')); os.replace(STATE + '.tmp', STATE)
while True:
    todo = [(c['tight'], k) for k, c in st['classes'].items() if not c['done'] and c['tight'] <= limit]
    if not todo: break
    todo.sort(); _, k = todo[0]; c = st['classes'][k]
    S = np.array(c['S'], dtype=object)
    t0 = time.time()
    if c['tight'] <= SMALL:
        srs = ridge_orbit_reps(S); method = 'cdd'
    else:
        path = f'sub/{k[:10]}.panda'; os.makedirs('sub', exist_ok=True)
        nstab, nt = write_panda(S, path, rng)
        out = run_panda(path)
        open(path[:-6] + '.out', 'w').write(out)
        ineqs = parse_ineqs(out); method = 'panda'
        if not ineqs or 'Exception' in out or 'rror' in out[-500:]:
            print('PANDA failure on', k[:10], out[-300:], flush=True); c['failed'] = True; save(); break
        srs = [[d - int(np.dot(cc, V64[i])) for i in range(NV)] for cc, d in ineqs]
    ineqs = srs
    nbr = {}
    for sr in srs:
        G = rotate(S, sr)
        assert min(G) >= 0
        cf, stb = canon(G); kk = key(cf)
        nbr[kk] = nbr.get(kk, 0) + 1
        if kk not in st['classes']:
            Gl = [int(t) for t in G]
            st['classes'][kk] = dict(S=Gl, tight=Gl.count(0), maxslack=max(Gl), orbit=GROUP_ORDER // stb, stab=stb, done=False, found_from=k[:10])
            print('  NEW class tight', Gl.count(0), 'maxslack', max(Gl), 'orbit', GROUP_ORDER // stb, flush=True)
    c['done'] = True; c['ridge_classes'] = len(ineqs); c['neighbour_classes'] = sorted(kk[:10] for kk in nbr); c['secs'] = round(time.time() - t0, 1); c['method'] = method
    st['log'].append(dict(cls=k[:10], tight=c['tight'], ridge_classes=len(ineqs), nbr=len(nbr), secs=c['secs']))
    save()
    tot = sum(x['orbit'] for x in st['classes'].values())
    print(f"done {k[:10]} tight={c['tight']} ridges={len(ineqs)} nbrclasses={len(nbr)} {c['secs']}s | classes={len(st['classes'])} processed={sum(x['done'] for x in st['classes'].values())} facets={tot}", flush=True)
print('FINISHED (limit %d): classes' % limit, len(st['classes']), 'all done:', all(x['done'] for x in st['classes'].values()), 'facets', sum(x['orbit'] for x in st['classes'].values()))
