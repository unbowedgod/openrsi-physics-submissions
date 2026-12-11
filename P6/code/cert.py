"""Exact certificate check for submission/protocol.json  {"stabilizers": [...], "r0": "<decimal>"}.

Our own re-implementation of the task's acceptance test (the official tests/check.py is gated
and was not run). With t = r/sqrt3 and a fixed output orientation s in {+-1}^3:
  W_I(t)  = signed weight enumerator of the stabilizer group   (success probability ~ W_I > 0)
  G(t)    = s.(W_X, W_Y, W_Z)(t) - 3 t W_I(t)                  (r_out > r  <=>  G > 0)
Claim: W_I > 0 on [t0, 1/sqrt3] and G > 0 on [t0, 1/sqrt3), t0 = r0/sqrt3.
Method: G = (3t^2-1)^k H with H(1/sqrt3) != 0 (exact division); on [t0,1/sqrt3) the factor is
nonzero with sign (-1)^k. Real roots of H and W_I are isolated in rational intervals (sympy) and
compared with the irrational endpoints exactly via squares (x < a/sqrt3 <=> 3x^2 < a^2 for x>=0).
"""
import os, sys, json, itertools
from fractions import Fraction
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stab import code_polys

t = sp.symbols('t')


def F(q):
    q = sp.Rational(q)
    return Fraction(int(q.p), int(q.q))


def below(x, a):
    """x < a/sqrt(3) exactly, a > 0 rational."""
    return x < 0 or 3 * x * x < a * a


def roots_in_closed(P, a, b):
    """isolating intervals of real roots of squarefree P in [a/sqrt3, b/sqrt3] (0 < a < b rationals).
    A root that cannot be separated from an endpoint is reported as 'undecided' (counts as failure)."""
    out = []
    for (lo, hi), _ in P.intervals():
        lo, hi = F(lo), F(hi)
        decided = False
        for _ in range(400):
            cl = (below(lo, a), below(lo, b))
            ch = (below(hi, a), below(hi, b))
            if cl == ch:
                decided = True
                break
            nlo, nhi = P.refine_root(lo, hi, eps=(hi - lo) / 8)
            lo, hi = F(nlo), F(nhi)
        if not decided:
            out.append(('undecided', str(lo), str(hi)))
        elif (not cl[0]) and cl[1]:
            out.append((str(lo), str(hi)))
    return out


def certify(stabs, r0str):
    r0 = Fraction(r0str)
    n, WI, WX, WY, WZ = code_polys(stabs)
    WIp = sp.Poly(sum(c * t ** i for i, c in enumerate(WI)), t)
    q = sp.Poly(3 * t ** 2 - 1, t)
    results = []
    for s in itertools.product((1, -1), repeat=3):
        G = sp.Poly(sum((s[0] * a + s[1] * b + s[2] * c) * t ** i for i, (a, b, c) in enumerate(zip(WX, WY, WZ))), t) \
            - sp.Poly(3 * t, t) * WIp
        if G.is_zero:
            continue
        k = 0
        H = G
        while H.rem(q).is_zero:
            H = H.quo(q)
            k += 1
        if k == 0:
            results.append({'orientation': s, 'valid': False, 'reason': 'r_out(1) != 1'})
            continue
        Hs = sp.Poly(sp.sqf_part(H.as_expr()), t)
        Ws = sp.Poly(sp.sqf_part(WIp.as_expr()), t)
        rH = roots_in_closed(Hs, r0, Fraction(1))
        rW = roots_in_closed(Ws, r0, Fraction(1))
        # sign test at a rational point strictly inside (t0, 1/sqrt3): midpoint in r mapped to t
        rm = (r0 + 1) / 2
        # rational tp with t0 < tp < 1/sqrt3: bisect on squares
        lo, hi = Fraction(0), Fraction(1)
        for _ in range(200):
            mid = (lo + hi) / 2
            if 3 * mid * mid < rm * rm:
                lo = mid
            else:
                hi = mid
        tp = sp.Rational(lo.numerator, lo.denominator)
        assert not below(lo, r0) and below(lo, Fraction(1))
        gpos = G.eval(tp) > 0
        wpos = WIp.eval(tp) > 0
        ok = (not rH) and (not rW) and gpos and wpos
        results.append({'orientation': s, 'valid': bool(ok), 'k': k, 'G_factored': str(sp.factor(G.as_expr())),
                        'W_I': str(WIp.as_expr()), 'roots_H_in_[t0,1/sqrt3]': rH, 'roots_WI_in_[t0,1/sqrt3]': rW,
                        'G(tp)>0': bool(gpos), 'tp': str(tp)})
        if ok:
            return {'n': n, 'r0': f'{r0.numerator}/{r0.denominator}', 'valid': True, 'cert': results[-1]}
    return {'n': n, 'r0': f'{r0.numerator}/{r0.denominator}', 'valid': False, 'tried': results}


if __name__ == '__main__':
    p = json.load(open(sys.argv[1]))
    print(json.dumps(certify(p['stabilizers'], p['r0']), indent=1, default=str))
