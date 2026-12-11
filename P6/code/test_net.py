import sys, math, itertools
sys.path.insert(0, '.')
import numpy as np
from gen_eval import *
from choi import m3_state_generators, choi_polys, t_axis, ROT
from m3scan import load_magma
from stab import parse
codes = load_magma(__import__('os').path.join(__import__('os').environ.get('P6_DB', 'data/munemasa/'), '6.magma'))
N6, rows = codes[1]
H = [parse(s)[0] for s in m3_state_generators(rows, N6)]

def shift(gens, off):
    return [(k, x << off, z << off) for (k, x, z) in gens]

def clifford_leg(gens, q, R):
    """conjugate qubit q by the single-qubit Clifford whose Bloch action is rotation R (3x3 signed perm)."""
    out = []
    for (k, x, z) in gens:
        lam = herm_sign((k, x, z))
        a, b = (x >> q) & 1, (z >> q) & 1
        if a == 0 and b == 0:
            out.append((k, x, z)); continue
        L = {(1, 0): 0, (1, 1): 1, (0, 1): 2}[(a, b)]
        v = R @ np.eye(3, dtype=int)[L]
        kk = int(np.nonzero(v)[0][0]); sg = int(v[kk])
        na, nb_ = [(1, 0), (1, 1), (0, 1)][kk]
        x2 = (x & ~(1 << q)) | (na << q); z2 = (z & ~(1 << q)) | (nb_ << q)
        out.append(herm(x2, z2, lam * sg))
    return out

def network(nodes, edges, twists=None):
    gens = []
    for i in range(nodes):
        gens += shift(H, 6 * i)
    N = 6 * nodes
    # contract edges one by one, tracking qubit labels
    labels = list(range(N))
    for ei, ((u, lu), (v, lv)) in enumerate(edges):
        a = labels.index(6 * u + lu); b = labels.index(6 * v + lv)
        if twists is not None:
            gens = clifford_leg(gens, a, twists[ei])
        gens = bell_contract(gens, a, b)
        if gens is None:
            return None, None
        labels = [l for l in labels if l not in (6 * u + lu, 6 * v + lv)]
    return gens, labels

if __name__ == "__main__":
    g, lab = network(2, [((0, 5), (1, 5))])
    print('two hexacodes, one edge: ngens', len(g), 'qubits', len(lab))
    gk, gx, gz = arrays(g); N = len(lab); tp = tpow(N); c7 = math.sqrt(7)
    best = 0
    for j in range(N):
        for s in range(20):
            b, SX, SY, SZ = corner_anneal(gk, gx, gz, N, j, tp, c7, 3000, 0.05, 0.0005, s, 0, 0, 0)
            best = max(best, b)
    print('best corner-anneal ratio', best)
