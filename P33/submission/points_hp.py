"""High-precision rigorous point runs (N=0) for the 16 segments. Usage: points_hp.py PREC P Q SEGLIST OUT"""
import sys, json, time
sys.path.insert(0, '.')
from flint import arb
import kam3b as K
from common import ser, setup
prec, p, q = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
segs = [int(s) for s in sys.argv[4].split(',')]
K.setprec(prec, p)
E, centers, _ = setup()
js = K.JetSpace(4, 0)
out = {}
for i in segs:
    z, mid, sgn = centers[i]
    t0 = time.time()
    r = K.segment_map(js, K.section_jets(js, z), E, mid, sgn, p=p, q=q)
    out[str(i)] = dict(start=[ser(x) for x in z], E=ser(E), image=[ser(J[0]) for J in r['red']], time=ser(r['time']), letter=r['letter'], dir=r['dir'],
                       steps=r['steps'], minr=r['minr2'] ** 0.5)
    print('seg %d steps %d wall %.1f maxrad %.2e' % (i, r['steps'], time.time() - t0,
          max(float(J[0].rad()) for J in r['red'])), flush=True)
    json.dump(out, open(sys.argv[5], 'w'))
