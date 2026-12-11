"""R4 (review): second independent engine (Normaliz 3.11.1, exact, run in WSL) for the ridges of one
non-positivity class, as a cross-check of PANDA where cdd is too slow.
Ridges of class K = support hyperplanes of conv(vert K) (Normaliz input type 'polytope', CG coordinates).
Each hyperplane is checked exactly: valid on vert K, tight set of affine rank 46 (a facet of K).
Then: orbit reduction by the exact stabilizer, exact rotation to the neighbouring facet of L, facet-rank
check of the neighbour, slack < 256 guard, canonical class via canon2244. Writes r4norm/<idx>.json.
Usage (from replay_work/ after replay.py; Normaliz in WSL Ubuntu): python ../code/r4_normaliz.py <idx> [threads]"""
import sys, os, json, time, hashlib, subprocess, re, numpy as np
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from subrun import *
from canon2244 import canon, stabilizer_fast, apply
from bellpoly import rank_exact
idx = int(sys.argv[1]); thr = int(sys.argv[2]) if len(sys.argv) > 2 else 1
st = json.load(open('adm_state.json'))
known = set(st['classes'].keys())
cls = sorted([(c['tight'], k) for k, c in st['classes'].items() if c['tight'] != 240])
tight, k = cls[idx]; c = st['classes'][k]
S = np.array(c['S'], dtype=object)
W = [i for i in range(NV) if S[i] == 0]
os.makedirs('r4norm', exist_ok=True)
base = f'r4norm/k{idx:02d}'
with open(base + '.in', 'w', newline='\n') as f:
    f.write(f'amb_space {D + 1}\npolytope {len(W)}\n')
    for i in W: f.write(' '.join(str(int(t)) for t in VCG[i]) + '\n')
    f.write('SupportHyperplanes\n')
t0 = time.time()
print(json.dumps(dict(idx=idx, cls=k[:10], tight=tight, start=time.strftime('%Y-%m-%d %H:%M:%S'), pid=os.getpid())), flush=True)
wpath = '/mnt/c' + os.path.abspath(base).replace('\\', '/')[2:]
r = subprocess.run(['wsl', '-d', 'Ubuntu', '--', 'bash', '-c', f'ulimit -v 3000000; OMP_NUM_THREADS={thr} normaliz -x={thr} -c "{wpath}.in" > "{wpath}.log" 2>&1; echo rc=$?'],
                   capture_output=True, text=True)
t_norm = time.time() - t0
print(r.stdout.strip(), json.dumps(dict(normaliz_secs=round(t_norm, 1))), flush=True)
txt = open(base + '.out').read()
m = re.search(r'^(\d+) support hyperplanes:', txt, re.M)
nsh = int(m.group(1))
lines = txt[m.end():].strip().splitlines()[:nsh]
H = [[int(t) for t in l.split()] for l in lines]
assert len(H) == nsh and all(len(h) == D + 1 for h in H)
# Normaliz homogenised: last coordinate is the homogenising variable, hyperplane h: h[:D].x + h[D] >= 0
rs = []; bad = 0
for h in H:
    sl = [h[D] + sum(h[j] * int(VCG[i][j]) for j in range(D) if h[j]) for i in range(NV)]
    if min(sl[i] for i in W) < 0: bad += 1; continue
    rs.append(sl)
nonridge = 0
for sl in rs:
    Tt = [i for i in W if sl[i] == 0]
    if rank_exact([[1] + list(map(int, VCG[i])) for i in Tt]) - 1 != D - 2: nonridge += 1
IDXT = np.arange(256).reshape(4, 4, 4, 4)
gams = [apply(IDXT, g).ravel() for g in stabilizer_fast(S)]
seen = set(); srs = []
for sl in rs:
    tset = frozenset(i for i in W if sl[i] == 0)
    if tset in seen: continue
    srs.append(sl)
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
res = dict(idx=idx, cls=k[:10], tight=tight, method=f'normaliz 3.11.1 ({len(rs)} ridges, {len(srs)} stabilizer orbits)',
           ridges=len(rs), invalid_hyperplanes=bad, non_ridge_hyperplanes=nonridge, stabilizer_orbits=len(srs),
           r1_panda_ridge_classes=c.get('ridge_classes'), neighbour_classes=sorted(nbr), unknown_neighbours=unknown,
           nonfacet_neighbours=nonfacet, max_neighbour_slack=maxslack, r1_neighbour_classes=r1, same_as_r1=sorted(nbr) == r1,
           normaliz_secs=round(t_norm, 1), secs=round(time.time() - t0, 1))
json.dump(res, open(f'r4norm/{idx:02d}.json', 'w'), indent=1)
print(json.dumps({k2: v for k2, v in res.items() if 'neighbour_classes' not in k2}), flush=True)
