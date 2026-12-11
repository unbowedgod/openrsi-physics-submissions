"""R2 stress test of the rigorous tail bounds: rerun segments with low Taylor order and large steps (big,
non-negligible truncation tails) and check that every enclosure still contains the high-order R1 jets.
Usage: python -I r2_tails.py PREC P Q SEG N   (compares with jets_*.json of the R1 run)"""
import sys, json, glob
sys.path.insert(0, '.')
from flint import arb
import kam3b as K
from common import de, setup
prec, p, q, seg, N = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
K.setprec(prec, p)
E, centers, _ = setup()
ref = {}
for f in glob.glob('jets_*.json'):
    d = json.load(open(f))
    ref.update(d['segments'])
    eps = arb(2) ** d['eps_exp']
js = K.JetSpace(4, N)
js3 = K.JetSpace(4, 3)
z, mid, sgn = centers[seg]
r = K.segment_map(js, K.section_jets(js, z, radius=eps), E, mid, sgn, p=p, q=q)
worst, ok = 0.0, True
for a in range(4):
    for k in range(js.M):
        lo = r['red'][a][k]
        hi = de(ref[str(seg)]['jets'][a][js3.idx[js.mons[k]]])
        ok = ok and lo.overlaps(hi)
        worst = max(worst, float(abs(lo.mid() - hi.mid())) / float(lo.rad() + hi.rad()))
print('seg %d p %d q %.2f N %d steps %d: low-order radii by degree %s; all overlap R1: %s; '
      'max |mid diff| / (rad sum) = %.3f' % (seg, p, q, N, r['steps'],
      ' '.join('%.1e' % max(float(J[k].rad()) for J in r['red'] for k in range(js.M) if js.deg[k] == dg)
               for dg in range(N + 1)), ok, worst), flush=True)
