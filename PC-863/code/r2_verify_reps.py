"""R2: independent verification of the facet-class representatives (slack vectors in a state JSON):
validity, facet-ness (exact rational rank), pairwise inequivalence and orbit sizes, using an explicit
enumeration of the relabelling group on the 16x16 (Alice strategy x Bob strategy) slack matrix
(bellpoly-style, independent of canon2244)."""
import sys, os, json, itertools, math, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bellpoly import setup, rank_exact
X = Y = 2; A = B = 4
coords, cidx, strat, sidx, V = setup(X, Y, A, B)
def local_ops(M, K):
    strats = list(itertools.product(range(K), repeat=M)); si = {s: i for i, s in enumerate(strats)}
    return np.array([[si[tuple(sig[x][s[sx[x]]] for x in range(M))] for s in strats]
                     for sx in itertools.permutations(range(M)) for sig in itertools.product(list(itertools.permutations(range(K))), repeat=M)])
PA = local_ops(X, A); PB = local_ops(Y, B); G = len(PA) * len(PB) * 2
Vl = [list(map(int, v)) for v in V]
dimL = rank_exact([[1] + v for v in Vl]) - 1
def canon_and_stab(S):
    best = None; stab = 0
    for M in (S, S.T):
        for pa in PA:
            C = M[pa][:, PB].transpose(1, 0, 2)            # (|PB|,16,16)
            stab += int(np.all(C == S, axis=(1, 2)).sum())
            flat = np.ascontiguousarray(C.reshape(len(PB), -1).astype(np.uint8))
            v = flat.view(np.dtype((np.void, 256)))[:, 0]
            cand = bytes(np.sort(v)[0])
            if best is None or cand < best: best = cand
    return best, stab
st = json.load(open(sys.argv[1]))
reps = list(st['classes'].values())
seen = {}; total = 0; ok = True; rows = []
for k, c in enumerate(reps):
    S = np.array(c['S'], dtype=np.int64).reshape(16, 16)
    valid = bool((S >= 0).all())
    tight = [Vl[i] for i in range(256) if c['S'][i] == 0]
    isfacet = valid and rank_exact([[1] + v for v in tight]) - 1 == dimL - 1
    cf, stab = canon_and_stab(S)
    dup = seen.get(cf); seen.setdefault(cf, k)
    orbit = G // stab; total += orbit
    ok &= isfacet and dup is None and G % stab == 0 and orbit == c['orbit']
    rows.append(dict(cls=k + 1, tight=len(tight), maxslack=int(S.max()), facet=isfacet, stab=stab, orbit=orbit, orbit_matches_canon2244=(orbit == c['orbit']), duplicate_of=dup))
    print(rows[-1], flush=True)
res = dict(scenario='(2,2,4,4)', dimL=dimL, group_order=G, classes=len(reps), distinct=len(seen), total_facets=total, all_ok=bool(ok))
print(json.dumps(res))
json.dump(dict(summary=res, classes=rows), open(sys.argv[2], 'w'), indent=1)
