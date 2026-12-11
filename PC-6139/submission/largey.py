"""Region y >= Y of the fundamental domain: F_{2 sig}(z) > 0 > F_{2 sig}(rho).
F(z) >= R0(y) - err(y) with
 R0 = 2 y^sig [ (sig log y - 1) zeta(2 sig) + 2 sig zeta'(2 sig) ]   (row m = 0, exact)
 err = (2 sig/e + 1) [ 2 y^-g zeta(2g) + 2 B y^(1-g) zeta(2 sig - 2) ],  g = sig - 1/2,
       B = sqrt(pi) Gamma(sig-1)/Gamma(sig-1/2)                         (rows m != 0, q >= m^2 y >= 1)
R0 is increasing for log y > -2 zeta'(2sig)/zeta(2sig); err is decreasing in y. F(rho) < 0 since all |p|>1."""
from flint import arb, arb_series
import sys

def zeta_and_deriv(t):
    z = arb_series([t, 1]).zeta()
    return z[0], z[1]

def check(Y, s_lo, s_hi, step):
    Yb = arb(Y)
    ok = True
    worst = None
    k = 0
    s = s_lo
    while s < s_hi - 1e-12:
        e = min(s + step, s_hi)
        sg = arb((s + e) / 2, (e - s) / 2).union(arb(s)).union(arb(e))
        z, zp = zeta_and_deriv(2 * sg)
        R0 = 2 * Yb ** sg * ((sg * Yb.log() - 1) * z + 2 * sg * zp)
        g = sg - arb(1) / 2
        B = arb.pi().sqrt() * (sg - 1).gamma() / (sg - arb(1) / 2).gamma()
        err = (2 * sg / arb(1).exp() + 1) * (2 * Yb ** (-g) * (2 * g).zeta() + 2 * B * Yb ** (1 - g) * (2 * sg - 2).zeta())
        mono = Yb.log() + 2 * zp / z      # > 0 needed
        lb = R0 - err
        good = bool(lb > 0) and bool(mono > 0)
        ok &= good
        if worst is None or lb.lower() < worst[0]:
            worst = (float(lb.lower()), s, e)
        k += 1
        s = e
    return ok, k, worst

if __name__ == '__main__':
    Y = float(sys.argv[1]); slo = float(sys.argv[2]); shi = float(sys.argv[3])
    print(check(Y, slo, shi, 0.01))
