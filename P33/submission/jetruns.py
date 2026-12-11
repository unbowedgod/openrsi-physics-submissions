"""Rigorous 3-jets of the segment maps P_i over X_i = z_i + [-eps, eps]^4 (z_i from moth1_setup.json).
Usage: python -I jetruns.py PREC P Q EPS_EXP SEGLIST OUT.json"""
import sys, json, time
sys.path.insert(0, '.')
from flint import arb
import kam3b as K
from common import ser, setup

prec, p, q, epsexp = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
segs = [int(s) for s in sys.argv[5].split(',')]
K.setprec(prec, p)
E, centers, _ = setup()
eps = arb(2) ** epsexp
js = K.JetSpace(4, 3)
out = {'prec': prec, 'p': p, 'q': q, 'eps_exp': epsexp, 'E': ser(E), 'segments': {}}
for i in segs:
    z, mid, sgn = centers[i]
    t0 = time.time()
    r = K.segment_map(js, K.section_jets(js, z, radius=eps), E, mid, sgn, p=p, q=q)
    out['segments'][str(i)] = dict(
        start=[ser(x) for x in z], mid=mid, sgn=sgn, end_letter=r['letter'], end_dir=r['dir'],
        jets=[[ser(c) for c in J] for J in r['red']], jet_time=ser(r['time']),
        steps=r['steps'], minr=r['minr2'] ** 0.5, wall=time.time() - t0)
    rads = [max(float(J[k].rad()) for J in r['red'] for k in range(js.M) if js.deg[k] == dg) for dg in range(4)]
    print('seg %d %s%+d->%s%+d steps %d wall %.0fs rad by degree %s' % (
        i, mid, sgn, r['letter'], r['dir'], r['steps'], time.time() - t0, ' '.join('%.1e' % x for x in rads)),
        flush=True)
    json.dump(out, open(sys.argv[6], 'w'))
