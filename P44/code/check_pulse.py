"""Rigorous (Arb ball) full two-atom check of an integer-format pulse (our stand-in for the gated official checker).
Model: per atom |0>,|1>,|r>, ideal blockade (|rr> removed), H = sum_k (1+eps_k)(Omega/2 |r><1|_k + h.c.) [any fixed
convention; conjugation maps one to the other], piecewise constant Omega_j = (x_j+i y_j)/S, durations dt_j/S, all exact
rationals. Encloses final amplitudes of |01>,|10>,|11> and first derivatives in eps1, eps2 (jets, closed-form segment
unitaries). Reports: |Omega|max, duration, gate error vs CZ(theta) with theta = arg<01|U|01>, Rydberg leakage amplitudes,
derivative norms. usage: check_pulse.py pulse.json [prec]"""
import sys, json, math
from fractions import Fraction
from flint import arb, acb, ctx, fmpq
sys.path.insert(0, __file__.rsplit('\\', 1)[0] if '\\' in __file__ else '.')
from verify_full import J, jsqrt, jcos, jsin
def main():
    d = json.load(open(sys.argv[1])); ctx.prec = int(sys.argv[2]) if len(sys.argv) > 2 else 128
    S = d['scale']; segs = d['segments']
    assert all(x*x + y*y <= S*S for _, x, y in segs)
    T = sum(Fraction(s[0], S) for s in segs)
    a1, a2 = J(1, 1, 0), J(1, 0, 1); aa = jsqrt(a1*a1 + a2*a2); I = acb(0, 1)
    s01 = [J(1), J(0)]; s10 = [J(1), J(0)]; s11 = [J(1), J(0), J(0)]
    cache = {}
    for dtn, x, y in segs:
        om = arb(x*x + y*y).sqrt()/S
        e = acb(arb(x), arb(y))/arb(x*x + y*y).sqrt(); ec = e.conjugate()
        dt = arb(fmpq(dtn, S))
        def coef(a):
            th = a*acb(om*dt/2); cm = jcos(th) - 1; sn = jsin(th)
            return cm, sn
        def two(s, a):
            c, rr = s; cm, sn = coef(a)
            return [c + cm*c - I*sn*e*rr, rr + cm*rr - I*sn*ec*c]
        s01 = two(s01, a2); s10 = two(s10, a1)
        c, p1, p2 = s11; cm, sn = coef(aa)
        vp = a1*p1 + a2*p2
        nc = c + cm*c - I*(sn/aa)*e*vp
        corr = (cm/(aa*aa))*vp - I*(sn/aa)*ec*c
        s11 = [nc, p1 + a1*corr, p2 + a2*corr]
    u01, u10, u11 = s01[0], s10[0], s11[0]
    ub = lambda z: float(abs(z).upper())
    tgt11 = -u01.v*u01.v/abs(u01.v)**2
    out = {'segments': len(segs), 'duration_exact': f"{T.numerator}/{T.denominator}", 'duration': float(T),
           'max|Omega|<=1': True,
           '|<01|U|01>-<10|U|10>|': ub(u01.v-u10.v), '1-|<01|U|01>|': float((1-abs(u01.v)).upper()),
           '|<11|U|11>+e^{2i theta}|': ub(u11.v - tgt11),
           'max_rydberg_amp': max(ub(s01[1].v), ub(s10[1].v), ub(s11[1].v), ub(s11[2].v)),
           'max|d/deps1|': max(ub(z.a) for z in s01+s10+s11), 'max|d/deps2|': max(ub(z.b) for z in s01+s10+s11),
           'theta_over_pi': float(u01.v.arg().mid())/math.pi}
    print(json.dumps(out))
main()
