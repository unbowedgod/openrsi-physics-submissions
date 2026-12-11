"""Independent rigorous check in the FULL two-atom model (no alpha/sqrt2 reduction, no Legendre-equation system).
Takes the Krawczyk box (centre c, radius r) and encloses, for EVERY coefficient vector in the box (hence for the exact
zero proved by krawczyk.py), the final amplitudes of |01>, |10>, |11> and their first derivatives w.r.t. independent
amplitude errors eps1, eps2 (jets), with Arb balls. Segment unitaries in closed form:
  H = 1/2 (e^{i phi} |c><v| + h.c.),  v = a1|r1> + a2|1r> (|11> block) or a2|0r> (|01>) or a1|r0> (|10>), a=|v|,
  exp(-iH dt) = I + (cos(a dt/2)-1)(|c><c| + |v><v|/a^2) - i sin(a dt/2)/a (e^{i phi}|c><v| + e^{-i phi}|v><c|),
  a1 = 1+eps1, a2 = 1+eps2 (jets).  usage: verify_full.py pulse.json record.json [prec] [box]
  default: phases at the Krawczyk centre (point values, exact dyadic/ball arithmetic); 'box': whole box (wrapping-inflated)."""
import sys, json, math
import numpy as np
from flint import arb, acb, ctx, fmpq

class J:  # first-order jet in (eps1, eps2) with acb components
    __slots__ = ('v', 'a', 'b')
    def __init__(s, v, a=0, b=0): s.v, s.a, s.b = acb(v), acb(a), acb(b)
    def __add__(s, o): o = o if isinstance(o, J) else J(o); return J(s.v+o.v, s.a+o.a, s.b+o.b)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, J) else J(o); return J(s.v-o.v, s.a-o.a, s.b-o.b)
    def __mul__(s, o):
        if not isinstance(o, J): o = acb(o); return J(s.v*o, s.a*o, s.b*o)
        return J(s.v*o.v, s.a*o.v+s.v*o.a, s.b*o.v+s.v*o.b)
    __rmul__ = __mul__
    def __truediv__(s, o):
        inv = 1/o.v; return J(s.v*inv, (s.a*o.v - s.v*o.a)*inv*inv, (s.b*o.v - s.v*o.b)*inv*inv)
def jfun(x, f, df):  # real-analytic function of a jet
    d = df(x.v); return J(f(x.v), d*x.a, d*x.b)
def jsqrt(x): return jfun(x, lambda z: z.sqrt(), lambda z: 1/(2*z.sqrt()))
def jcos(x): return jfun(x, lambda z: z.cos(), lambda z: -z.sin())
def jsin(x): return jfun(x, lambda z: z.sin(), lambda z: z.cos())

def main():
    pul = json.load(open(sys.argv[1])); rec = json.load(open(sys.argv[2]))
    ctx.prec = int(sys.argv[3]) if len(sys.argv) > 3 else 128
    phi0 = np.array(pul['phi']); M = len(phi0)
    x = 2*(np.arange(M)+0.5)/M - 1
    Bf = np.polynomial.legendre.legvander(x, 11).T[1:]
    r = rec['radius']; cen = [arb(c) for c in rec['centre']]
    use_box = len(sys.argv) > 4 and sys.argv[4] == 'box'
    box = [c + arb(0, r) for c in cen] if use_box else cen
    dt = arb(fmpq(rec['T_num'], rec['T_den']))/M
    a1, a2 = J(1, 1, 0), J(1, 0, 1)
    I = acb(0, 1)
    # states: |01> -> (c=01, 0r); |10> -> (10, r0); |11> -> (11, r1, 1r)
    s01 = [J(1), J(0)]; s10 = [J(1), J(0)]; s11 = [J(1), J(0), J(0)]
    def blk(a):  # returns (cos(a dt/2)-1)/a^2 , sin(a dt/2)/a  for jet a
        th = a*acb(dt/2); cm = jcos(th) - 1; return cm, jsin(th)/a, (cm/(a*a))
    aa11 = jsqrt(a1*a1 + a2*a2)
    cm2, sn2, cq2 = blk(a2); cm1, sn1, cq1 = blk(a1); cm3, sn3, cq3 = blk(aa11)
    for k in range(M):
        ph = arb(float(phi0[k]))
        for i in range(11): ph += arb(float(Bf[i, k]))*box[i]
        e = acb(ph.cos(), ph.sin()); ec = acb(ph.cos(), -ph.sin())
        # two-level, v = a|r>:  U c = (1+cm) c - i sn e^{-iphi}... careful: H = 1/2(e^{i phi}|c><v| + e^{-i phi}|v><c|)
        def two(s, a, cm, sn, cq):
            c, rr = s  # rr = amplitude on unit |r>, v = a|r> -> <v|psi> = a rr
            vp = a*rr
            nc = c + cm*c - I*sn*e*vp
            # |v><v|/a^2 psi = rr |r> ; -i sn/a e^{-i phi} |v><c| psi = -i sn e^{-iphi} c |r> (|v>/a = |r>)
            nr = rr + cm*rr - I*sn*a*ec*c
            return [nc, nr]
        s01 = two(s01, a2, cm2, sn2, cq2)
        s10 = two(s10, a1, cm1, sn1, cq1)
        c, p1, p2 = s11  # p1 on |r1>, p2 on |1r>; v = a1|r1> + a2|1r>
        vp = a1*p1 + a2*p2                    # <v|psi>
        nc = c + cm3*c - I*sn3*e*vp
        corr = cq3*vp - I*sn3*ec*c      # coefficient multiplying |v>
        s11 = [nc, p1 + a1*corr, p2 + a2*corr]
    u01, u10, u11 = s01[0], s10[0], s11[0]
    # target with theta = arg u01: u11 = -u01^2 (|u01|=1)
    g = u11.v + u01.v*u01.v
    def ub(z): return float(abs(z).upper())
    out = {'M': M, 'T': f"{rec['T_num']}/{rec['T_den']}", 'mode': 'box' if use_box else 'centre', 'box_radius': r if use_box else 0, 'prec': ctx.prec,
           '|u01-u10|': ub(u01.v-u10.v), '1-|u01|_upper': float((1-abs(u01.v)).upper()),
           '|u11+u01^2|': ub(g),
           'max_rydberg_amp': max(ub(s01[1].v), ub(s10[1].v), ub(s11[1].v), ub(s11[2].v)),
           'max_deriv_eps1': max(ub(z.a) for z in s01+s10+s11),
           'max_deriv_eps2': max(ub(z.b) for z in s01+s10+s11),
           'theta1_over_pi': float(u01.v.arg().mid())/math.pi}
    print(json.dumps(out))
if __name__ == "__main__":
    main()
