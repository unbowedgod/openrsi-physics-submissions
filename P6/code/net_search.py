"""Loop networks of five-qubit perfect tensors (hexacode Choi states) with random Clifford twists on
internal wires; all outputs; corner annealing over all 8 corners per input. Screening only."""
import sys, math, json, time, random
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np
from gen_eval import *
from choi import m3_state_generators, ROT
from m3scan import load_magma
from stab import parse
from test_net import network, clifford_leg  # reuses definitions (module runs its small self-test once)

TOP = {
    'C4': (4, [(0, 1), (1, 2), (2, 3), (3, 0)]),            # n = 15
    'K4-e': (4, [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)]),  # n = 13
    'C5': (5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)]),    # n = 19
    'theta': (4, [(0, 1), (0, 1), (1, 2), (2, 3), (3, 0)]),  # double wire 0-1 plus cycle, n = 13
}
seed = int(sys.argv[1]); hours = float(sys.argv[2]); out = sys.argv[3]
rng = random.Random(seed)
f = open(out, 'a')
t0 = time.time(); c7 = math.sqrt(7)
while time.time() - t0 < hours * 3600:
    name = rng.choice(list(TOP))
    nodes, E = TOP[name]
    used = {i: list(range(6)) for i in range(nodes)}
    for i in used:
        rng.shuffle(used[i])
    ptr = {i: 0 for i in range(nodes)}
    edges = []
    for (u, v) in E:
        lu = used[u][ptr[u]]; ptr[u] += 1
        lv = used[v][ptr[v]]; ptr[v] += 1
        edges.append(((u, lu), (v, lv)))
    tw_idx = [rng.randrange(len(ROT)) for _ in edges]
    g, lab = network(nodes, edges, [ROT[i] for i in tw_idx])
    if g is None:
        f.write(json.dumps({'top': name, 'edges': edges, 'tw': tw_idx, 'zero': True}) + '\n'); f.flush()
        continue
    gk, gx, gz = arrays(g); N = len(lab); tp = tpow(N)
    best = (-1, None)
    for j in range(N):
        for s in range(2):
            b, SX, SY, SZ = corner_anneal(gk, gx, gz, N, j, tp, c7, 2500, 0.05, 0.0005, rng.randrange(2**31),
                                          rng.randrange(1 << N), rng.randrange(1 << N), rng.randrange(1 << N))
            if b > best[0]:
                best = (b, (j, SX, SY, SZ))
    f.write(json.dumps({'top': name, 'N': N, 'edges': edges, 'tw': tw_idx, 'best': best[0], 'arg': best[1]}) + '\n')
    f.flush()
