"""Local positivity near rho = 1/2 + i sqrt(3)/2 (exact): for sig in a slab and |h|_inf <= R (h = z - rho),
Phi(rho+h, sig) = 1/2 h^T H(rho,sig) h + R3,  Phi(rho,sig)=0, grad_xy Phi(rho,sig)=0 (order-3 stabilizer of rho).

The Ewald centre data are computed at the double-precision point p_f = (0.5, RY) with RY = float(sqrt(3)/2), which is
an exact dyadic number; p_f differs from rho by delta = sqrt(3)/2 - RY (|delta| < 1.2e-16, enclosed in Arb).
H(rho, sig) for sig in the slab is then enclosed rigorously by the mean value theorem in (y, sig):
    H(rho, sig) in H(p_f, sc) + D3_{..s}(B x slab) (sig - sc) + D3_{..y}(B x slab) delta,
where B is a box containing both p_f and the square N = rho + [-R, R]^2.
|R3| <= (1/6) M |h|_inf^3, M = sum over spatial triples MULT*|D3(B x slab)|.  Gershgorin lower bound mu.
Positive on N minus {rho} if R < 3 mu / M.

R = r + PAD with PAD = 1e-14, so N also contains the float square [RX-r, RX+r] x [RY-r, RY+r] whose boxes bnb.py
skips as "local" (the float rounding of RY +- r is < 1e-16)."""
import math, sys
from flint import arb
import cert4

RX, RY = 0.5, math.sqrt(3) / 2
PAD = 1e-14
RHO_Y = arb(3).sqrt() / 2
DELTA = RHO_Y - arb(RY)          # exact offset of the float expansion point, |DELTA| < 1.2e-16

def check(r, slo, shi):
    R = r + PAD
    assert abs(float(DELTA.mid())) + float(DELTA.rad()) < PAD
    sc = (slo + shi) / 2; hs = arb(0, (shi - slo) / 2)
    P, g, H = cert4.center_full(RX, RY, sc)
    # B contains rho + [-R,R]^2 and p_f (|delta| < PAD)
    D3 = cert4.third_direct(RX - R, RX + R, RY - R - PAD, RY + R + PAD, slo, shi)
    hxx = H[0] + D3[(0, 0, 2)] * hs + D3[(0, 0, 1)] * DELTA
    hxy = H[1] + D3[(0, 1, 2)] * hs + D3[(0, 1, 1)] * DELTA
    hyy = H[2] + D3[(1, 1, 2)] * hs + D3[(1, 1, 1)] * DELTA
    b = max(abs(hxy.lower()), abs(hxy.upper()))
    mu = min(hxx.lower(), hyy.lower()) - b
    M = arb(0)
    for t in [(0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)]:
        M += cert4.MULT[t] * abs(D3[t])
    M = M.upper()
    ok = mu > 0 and R < 3 * mu / M
    return ok, float(mu), float(M), float(3 * mu / M), dict(P=P.str(5), gx=g[0].str(5), gy=g[1].str(5))

if __name__ == '__main__':
    r = float(sys.argv[1])
    for s in [2.6, 3.5, 4.5, 5.5, 6.5, 7.0, 7.2]:
        print(r, s, check(r, s, s + 0.05))
