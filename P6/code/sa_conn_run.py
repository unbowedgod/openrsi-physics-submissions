import sys, math, time, json
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np
from graphsa import *
N = int(sys.argv[1]); runs = int(sys.argv[2]); iters = int(sys.argv[3]); seed0 = int(sys.argv[4]); out = sys.argv[5]
p = float(sys.argv[6]) if len(sys.argv) > 6 else 0.4
tp = tpow(N); c7 = math.sqrt(7)
f = open(out, 'a')
rng = np.random.default_rng(seed0)
t0 = time.time()
for r in range(runs):
    edges = [(a, b) for a in range(N) for b in range(a + 1, N) if rng.random() < p]
    adj = adj_from_edges(N, edges)
    SX, SY, SZ = [int(rng.integers(0, 1 << N)) & ~1 for _ in range(3)]
    best, badj, bSX, bSY, bSZ = anneal_conn(adj, N, SX, SY, SZ, tp, c7, iters, 0.05, 0.0005, int(rng.integers(0, 2**31)))
    f.write(json.dumps({'N': N, 'best': best, 'adj': [int(a) for a in badj], 'SX': int(bSX), 'SY': int(bSY), 'SZ': int(bSZ)}) + '\n'); f.flush()
    print(r, '%.12f' % best, '%.1fs' % (time.time() - t0), flush=True)
