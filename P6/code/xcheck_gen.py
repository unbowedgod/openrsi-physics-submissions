import sys, math, random
sys.path.insert(0, '.')
import numpy as np
from gen_eval import *
from choi import choi_polys, ROT
from stab import parse
from test_net import clifford_leg
from choi import to_string
random.seed(11); worst = 0
for trial in range(15):
    N = random.randint(4, 9)
    # random graph state then random local Cliffords
    gens = []
    for v in range(N):
        x = 1 << v; z = 0
        for u in range(N):
            if u != v and random.random() < 0.5 and True:
                pass
        gens.append((0, x, 0))
    adj = [[0]*N for _ in range(N)]
    for a in range(N):
        for b in range(a+1, N):
            if random.random() < 0.5: adj[a][b] = adj[b][a] = 1
    gens = [herm(1 << v, sum(1 << u for u in range(N) if adj[v][u]), random.choice((1, -1))) for v in range(N)]
    for q in range(N):
        gens = clifford_leg(gens, q, ROT[random.randrange(24)])
    j = random.randrange(N)
    SX, SY, SZ = [random.randrange(1 << N) & ~(1 << j) for _ in range(3)]
    gk, gx, gz = arrays(gens); tp = tpow(N)
    D, X, Y, Z = gen_evaluate(gk, gx, gz, N, j, SX, SY, SZ, tp)
    corners = {i: (-1 if (SX >> i) & 1 else 1, -1 if (SY >> i) & 1 else 1, -1 if (SZ >> i) & 1 else 1) for i in range(N) if i != j}
    P = choi_polys([to_string(g, N) for g in gens], j, corners)
    ev = lambda c: sum(ci * TSTAR ** k for k, ci in enumerate(c))
    e = max(abs(D - ev(P['I'])), abs(X - ev(P['X'])), abs(Y - ev(P['Y'])), abs(Z - ev(P['Z'])))
    worst = max(worst, e)
print('gen_evaluate vs choi_polys max err', worst)
