import sys, math, json, random, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np
from gen_eval import arrays, tpow, gen_ratio
from choi import ROT
from test_net import network
from block_opt import ascend
cfg = json.loads(sys.argv[1]); outs = [int(a) for a in sys.argv[2].split(',')]; starts = int(sys.argv[3]); outp = sys.argv[4]
edges = [tuple(tuple(e) for e in ed) for ed in cfg['edges']]
g, lab = network(5 if cfg['top'] == 'C5' else 4, edges, [ROT[i] for i in cfg['tw']])
gk, gx, gz = arrays(g); N = len(lab); tp = tpow(N); c7 = math.sqrt(7)
rng = random.Random(sum(outs) * 1000 + starts)
f = open(outp, 'a'); t0 = time.time()
for j in outs:
    best = (-1, None)
    inits = [tuple(cfg['arg'][1:])] if cfg['arg'][0] == j else []
    inits += [tuple(rng.randrange(1 << N) & ~(1 << j) for _ in range(3)) for _ in range(starts)]
    for (SX, SY, SZ) in inits:
        SX &= ~(1 << j); SY &= ~(1 << j); SZ &= ~(1 << j)
        r, a, b, c = ascend(gk, gx, gz, N, j, SX, SY, SZ, tp, c7)
        if r > best[0]:
            best = (r, (a, b, c))
    f.write(json.dumps({'j': j, 'best': best[0], 'arg': best[1]}) + '\n'); f.flush()
    print(j, '%.12f' % best[0], '%.0fs' % (time.time() - t0), flush=True)
