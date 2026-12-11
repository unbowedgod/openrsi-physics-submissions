"""One parallel-shooting Newton step for the 16 section centres (non-rigorous; only moves the centres).
Usage: refine.py PTSDIR   (reads PTSDIR/pts_*.json, segA.npy; rewrites moth1_setup.json)"""
import sys, json, glob
sys.path.insert(0, '.')
import numpy as np
from flint import arb, arb_mat, ctx
from common import de, ser, setup
ctx.prec = 320
E, centers, d = setup()
pts = {}
for f in glob.glob(sys.argv[1] + '/pts_*.json'):
    pts.update(json.load(open(f)))
A = np.load('segA.npy')
n = 16
F = []
for i in range(n):
    img = [de(a) for a in pts[str(i)]['image']]
    F += [(img[k] - centers[(i + 1) % n][0][k]).mid() for k in range(4)]
print('max |F| before %.3e' % max(abs(float(x)) for x in F))
DF = arb_mat(4 * n, 4 * n)
for i in range(n):
    for a in range(4):
        for b in range(4):
            DF[4 * i + a, 4 * i + b] = arb(float(A[i][a][b]))
        DF[4 * i + a, 4 * ((i + 1) % n) + a] = arb(-1)
dZ = DF.solve(arb_mat(4 * n, 1, [-x for x in F]))
print('max |dZ| %.3e' % max(abs(float(dZ[r, 0].mid())) for r in range(4 * n)))
Cn = np.linalg.inv(np.array([[float(DF[r, c].mid()) for c in range(4 * n)] for r in range(4 * n)]))
print('||DF^-1||_inf %.3e' % np.abs(Cn).sum(axis=1).max())
for i in range(n):
    d['centers'][i]['z'] = [ser((centers[i][0][k] + dZ[4 * i + k, 0]).mid()) for k in range(4)]
d['note'] = d.get('note', '') + ' | centres refined by one Newton step (refine.py)'
json.dump(d, open('moth1_setup.json', 'w'), indent=1)
