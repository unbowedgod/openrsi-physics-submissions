"""R2 single-step test of the Taylor tail bound (where the tail is the whole radius of the enclosure).
For the start state of each segment: one low-order step (order P_LO, ratio Q_LO) gives an enclosure of the
state at tau = h; a reference integration (order 40, ratio 1/4, many steps, last step clipped to h) gives
a much tighter enclosure of the same state. The low-order ball must contain the reference.
Usage: python -I r2_steptail.py N P_LO Q_LO SEGLIST"""
import sys
sys.path.insert(0, '.')
from flint import arb
import kam3b as K
from common import setup
N, plo, qlo = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
segs = [int(s) for s in sys.argv[4].split(',')]
K.setprec(192, 40)
E, centers, _ = setup()
js = K.JetSpace(4, N)
worst_all = 0.0
for i in segs:
    z, mid, sgn = centers[i]
    Y0 = K.section_to_state(js, K.section_jets(js, z), E, mid, sgn)
    lo = K.Step(js, Y0, plo, qlo, 0.03)
    H = lo.h
    Ylo = lo.value(H)
    Y, t, Rd, nst = Y0, arb(0), 0.03, 0
    while True:
        st = K.Step(js, Y, 40, 0.25, Rd)
        nst += 1
        if not (t + st.h < H):
            Y = st.value(H - t)
            break
        Y = st.value(st.h)
        t = t + st.h
        Rd = max(min(1.25 * st.Rd, 0.6 * K.est_radius(st.C, 40)), 1e-9)
    ok, worst = True, 0.0
    for a in range(8):
        for k in range(js.M):
            ok = ok and Ylo[a][k].overlaps(Y[a][k])
            if float(Ylo[a][k].rad()) > 0:
                worst = max(worst, float(abs(Ylo[a][k].mid() - Y[a][k].mid())) / float(Ylo[a][k].rad()))
    worst_all = max(worst_all, worst)
    print('seg %2d N %d p %d q %.2f: h = %.3e (R %.3e), ref steps %d, low-order max rad %.2e, ref max rad %.2e, '
          'contains ref: %s, max |error| / tail bound = %.2e' % (
              i, N, plo, qlo, float(H), float(lo.Rd), nst, max(float(c.rad()) for J in Ylo for c in J),
              max(float(c.rad()) for J in Y for c in J), ok, worst), flush=True)
    assert ok
print('all contained; largest error/bound ratio %.2e' % worst_all)
