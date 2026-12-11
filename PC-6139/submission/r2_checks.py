"""R2 red-team: independent checks of the ingredients (floats / brute force, separate code paths)."""
import math, random
import numpy as np
import lat, cert2, cert3, cert4
from flint import arb
random.seed(1)

def Fdirect(x, y, s, N=120):
    m, n = np.meshgrid(np.arange(-N, N + 1), np.arange(-N, N + 1)); k = ~((m == 0) & (n == 0))
    m = m[k].astype(float); n = n[k].astype(float)
    q = ((m * x + n) ** 2 + (m * y) ** 2) / y
    return -np.sum((s * 0.5 * np.log(q) + 1) * q ** (-s / 2))

RX, RY = 0.5, math.sqrt(3) / 2
# 1. enumeration completeness (both cutoffs) by brute force on a grid of points in random boxes
bad = 0
for trial in range(40):
    w = random.choice([0.002, 0.02, 0.06])
    xlo = random.uniform(0, 0.5 - w); ylo = random.uniform(0.8, 2.0 - w)
    for lam0 in (cert2.lat.LAM0, math.pi * cert4.Q0):
        pts = set(lat.lattice_points(xlo, xlo + w, ylo, ylo + w, lam0=lam0))
        pts |= {(-a, -b) for (a, b) in pts}
        for xx in np.linspace(xlo, xlo + w, 5):
            for yy in np.linspace(ylo, ylo + w, 5):
                for mm in range(-30, 31):
                    for nn in range(-60, 61):
                        if (mm, nn) == (0, 0): continue
                        lam = math.pi * ((mm * xx + nn) ** 2 / yy + mm * mm * yy)
                        if lam <= lam0 * (1 - 1e-12) and (mm, nn) not in pts:
                            bad += 1
print('1. enumeration misses:', bad)

# 2. Ewald value vs independent direct float sums, random points and sigmas
mx = 0
for trial in range(25):
    x = random.uniform(0, 0.5); y = random.uniform(math.sqrt(1 - x * x), 2.0); s = random.uniform(5.2, 14.5)
    P, g, H = cert4.center_full(x, y, s / 2)
    d = Fdirect(x, y, s) - Fdirect(RX, RY, s)
    tol = 2e-6 if s < 7 else 1e-9
    mx = max(mx, abs(float(P.mid()) - d))
    if abs(float(P.mid()) - d) > tol + float(P.rad()):
        print('  MISMATCH', x, y, s, P, d)
print('2. max |Ewald - direct| =', mx, '(direct truncated at N=120; expected ~1e-6 at s~5)')

# 3. Taylor-model enclosures contain sampled true values
miss = 0; nchk = 0
for trial in range(12):
    w = random.choice([0.01, 0.03]); ws = random.choice([0.02, 0.05])
    xlo = random.uniform(0, 0.5 - w); ylo = random.uniform(max(0.87, math.sqrt(max(0, 1 - xlo ** 2))), 1.9)
    slo = random.uniform(3.0, 7.0 - ws)
    E = cert4.phi_box(xlo, xlo + w, ylo, ylo + w, slo, slo + ws)
    for _ in range(4):
        xx = random.uniform(xlo, xlo + w); yy = random.uniform(ylo, ylo + w); ss = random.uniform(slo, slo + ws)
        v = Fdirect(xx, yy, 2 * ss) - Fdirect(RX, RY, 2 * ss)
        nchk += 1
        if not (E.lower() - 1e-6 <= v <= E.upper() + 1e-6):
            miss += 1; print('  OUTSIDE', xlo, ylo, slo, E, v)
print('3. Taylor enclosure misses: %d / %d' % (miss, nchk))

# 4. direct-sum tail bound vs actual tail (q > Q0) at a point
x, y, s = 0.2, 1.1, 2.7
N = 400
m, n = np.meshgrid(np.arange(-N, N + 1), np.arange(-N, N + 1)); k = ~((m == 0) & (n == 0))
q = (((m * x + n) ** 2 + (m * y) ** 2) / y)[k]
for kk in range(5):
    act = np.sum(np.where(q > cert4.Q0, np.log(q) ** kk * q ** (-s), 0))
    bnd = cert3.tail_sum(1 / q.min(), s, kk, q0=cert4.Q0, sig_hi=s)
    print('4. k=%d tail actual(partial,N=400) %.3e  bound %.3e  ok=%s' % (kk, act, float(bnd.mid()), act <= float(bnd.lower())))

