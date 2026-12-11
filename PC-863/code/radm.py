"""Recursive symmetric adjacency decomposition on faces of L(2,2,4,4).
A face is given by its vertex set W (indices into the 256 deterministic vertices) and a group H of vertex
permutations (rows of an int array) preserving W. facets(W, H) returns representatives of the facet
classes of conv(W) under H, each as an integer slack vector on all 256 vertices (an affine functional
valid on W whose zero set in W is a facet of conv(W)).
Leaves: small faces -> cdd (exact); medium faces -> PANDA sub-run with maps from H; large faces ->
ADM with recursion on each facet class to obtain its ridges."""
import sys, os, time, json, hashlib, numpy as np
from fractions import Fraction
from math import gcd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adm2244 import VCG, V64, NV, D, affine_rank, nullspace_exact, random_ridge, _norm_int
from subrun import NAMES, parse_ineqs, run_panda, COLKEY
CDD_MAX_EXCESS = 24      # use cdd when |W| - dim(W) <= this
PANDA_MAX = 170          # use PANDA sub-run when |W| <= this
LOG = open('radm.log', 'a')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
def norm_on(s, W):
    """normalise integer/Fraction slack vector so that values on W are coprime integers"""
    s = [Fraction(t) for t in s]
    den = 1
    for t in s: den = den * t.denominator // gcd(den, t.denominator)
    s = [t * den for t in s]
    g = 0
    for i in W: g = gcd(g, int(s[i]))
    return [int(t / g) if (t / g).denominator == 1 else t / g for t in s]
def canon_on(s, W, H):
    Wl = np.array(sorted(W))
    sv = np.array([int(s[i]) for i in range(NV)], dtype=np.int64)
    M = sv[H[:, Wl]]                                  # |H| x |W|
    assert M.min() >= 0 and M.max() < 256
    b = np.ascontiguousarray(M.astype(np.uint8)).view(np.dtype((np.void, len(Wl))))[:, 0]
    return bytes(np.sort(b)[0])
def stab_of(T, H):
    mask = np.zeros(NV, bool); mask[list(T)] = True
    keep = mask[H[:, sorted(T)]].all(axis=1)
    return H[keep]
def rotate_in(W, sR, sr):
    TR = [i for i in W if sR[i] == 0]
    mu = max(Fraction(-Fraction(sr[i]), int(sR[i])) for i in W if sR[i] != 0)
    return norm_on([Fraction(sr[i]) + mu * int(sR[i]) for i in range(NV)], W)
def cdd_facets(W):
    import cdd.gmp as cdd
    Wl = sorted(W)
    mat = cdd.matrix_from_array([[1] + list(map(int, VCG[i])) for i in Wl], rep_type=cdd.RepType.GENERATOR)
    H = cdd.copy_inequalities(cdd.polyhedron_from_matrix(mat))
    out = []
    for i in range(len(H.array)):
        if i in H.lin_set: continue
        r = [Fraction(t) for t in H.array[i]]
        out.append([r[0] + sum(r[k + 1] * int(VCG[j][k]) for k in range(D)) for j in range(NV)])
    return out
def coordmap_of_vperm(h):
    Vg = V64[h]
    return [COLKEY[bytes(Vg[:, c].astype(np.uint8))] for c in range(V64.shape[1])]
def panda_facets(W, H, tag):
    os.makedirs('rsub', exist_ok=True)
    path = f'rsub/{tag}.panda'
    rng = np.random.default_rng(len(W))
    gens = H[rng.choice(len(H), size=min(12, len(H)), replace=False)] if len(H) > 1 else []
    lines = ["Names", " ".join(NAMES), "Maps"]
    for h in gens:
        phi = coordmap_of_vperm(h)
        lines.append(" ".join(NAMES[phi[c]] for c in range(len(NAMES))))
    lines.append("Vertices")
    for i in sorted(W): lines.append(" ".join(str(int(t)) for t in V64[i]))
    open(path, 'w', newline='\n').write("\n".join(lines) + "\n")
    out = run_panda(path)
    open(path[:-6] + '.out', 'w').write(out)
    ineqs = parse_ineqs(out)
    if not ineqs or 'Exception' in out:
        raise RuntimeError('PANDA failed on ' + tag + ': ' + out[-300:])
    return [[d - int(np.dot(c, V64[i])) for i in range(NV)] for c, d in ineqs]
def reduce_by(cands, W, H):
    seen = {}; reps = []
    for s in cands:
        s = norm_on(s, W)
        k = canon_on(s, W, H)
        if k not in seen: seen[k] = s; reps.append((k, s))
    return reps
CACHE = {}
def facets(W, H, depth=0, start=None):
    W = frozenset(W)
    d = affine_rank(sorted(W))
    tag = hashlib.sha1(np.array(sorted(W)).tobytes()).hexdigest()[:10]
    t0 = time.time()
    if len(W) - d <= CDD_MAX_EXCESS:
        reps = reduce_by(cdd_facets(W), W, H); how = 'cdd'
    elif len(W) <= PANDA_MAX:
        reps = reduce_by(panda_facets(W, H, tag), W, H); how = 'panda'
    else:
        how = 'adm'
        if start is None:
            rng = np.random.default_rng(1)
            sv = [int(t) for t in random_ridge(rng, [0 if i in W else 1 for i in range(NV)])]
        else: sv = start
        sv = norm_on(sv, W)
        classes = {canon_on(sv, W, H): dict(s=sv, done=False)}
        while True:
            todo = [k for k, c in classes.items() if not c['done']]
            if not todo: break
            todo.sort(key=lambda k: sum(1 for i in W if classes[k]['s'][i] == 0))
            k = todo[0]; c = classes[k]; sR = c['s']
            TR = frozenset(i for i in W if sR[i] == 0)
            HR = stab_of(TR, H)
            log('  ' * depth + f'[d{depth} {tag}] face |W|={len(W)} dim={d}: process facet |T|={len(TR)} stab={len(HR)} (classes so far {len(classes)})')
            for sr in facets(TR, HR, depth + 1):
                G = rotate_in(W, sR, sr)
                assert all(G[i] >= 0 for i in W)
                kk = canon_on(G, W, H)
                if kk not in classes: classes[kk] = dict(s=G, done=False)
            c['done'] = True
        reps = [(k, c['s']) for k, c in classes.items()]
    log('  ' * depth + f'[d{depth} {tag}] |W|={len(W)} dim={d} |H|={len(H)} via {how}: {len(reps)} facet classes, {time.time() - t0:.1f}s')
    return [s for k, s in reps]
