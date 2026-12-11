"""Explicit neighbourhood for the two-point class (python-flint arb upper bounds).

Chart theta = (t, u) in R^8 as in r1_hessian.py: L = exp(eps(t)) L0, a = exp(eps(t)) a0 + u, |theta|^2 = |t|^2 + |u|^2.
On the ball |theta| <= delta we bound M3 = sup |d^3/ds^3 E(theta + s e)| over unit directions e = (tau, v).
Then for 0 < |theta| = r <= delta:  E(theta) - E(0) >= (mu/2) r^2 - (M3/6) r^3  (gradient is exactly 0 by symmetry,
mu = certified lower bound on lambda_min(H) from r1_hessian.py), which is > 0 for r < 3 mu / M3.

Ingredients (all elementary; see README):
  * ||d^n/ds^n exp(A + s B)|| <= ||B||^n exp(||A||), with ||B||_op <= |tau| <= 1, ||A||_op <= |t| <= delta.
  * real-space point x (x in L0\\0 or x in L0 + a0): r(s) = exp(eps(s)) x + [coset] u(s);
      |r'| <= e^delta |x||tau| + [coset]|v| <= sqrt(e^{2 delta}|x|^2 + [coset]), |r''|, |r'''| <= e^delta |x|;  e^-delta |x| - [coset] delta <= |r| <= e^delta |x| + delta.
    F = f(|r|): |F'''| <= ||D^3F|| |r'|^3 + 3 ||D^2F|| |r'| |r''| + ||DF|| |r'''|,
      ||DF|| = |f'|, ||D^2F|| <= |f''| + |f'|/rho, ||D^3F|| <= |f'''| + 6(|f''|/rho + |f'|/rho^2).
  * reciprocal q0 in L0^*\\0: G = (1/2pi)(1 + cos phi) h(Q), q(s) = exp(-eps(s)) q0, Q = |q|^2, phi = 2pi q0.a0 + 2pi q.u;
      |q^(n)| <= e^delta |q0|, |Q'| <= 2 e^{2delta}|q0|^2, |Q''| <= 4 e^{2delta}|q0|^2, |Q'''| <= 8 e^{2delta}|q0|^2,
      |phi'| <= 2pi e^d|q0| sqrt(d^2+1), |phi''| <= 2pi e^d|q0|(d+1), |phi'''| <= 2pi e^d|q0|(d + 2/sqrt 3);  Leibniz + Faa di Bruno with |sin|, |cos| <= 1.
Usage: python -I r1_radius.py delta mu
"""
import sys, itertools
from fractions import Fraction as Fr
from flint import arb, ctx
ctx.prec = 128

DELTA = arb(sys.argv[1]) if len(sys.argv) > 1 else arb('0.005')
MU = arb(sys.argv[2]) if len(sys.argv) > 2 else arb('0.108474173636')
R1 = 9.0                       # explicit sum radius (in |x| and |q0|)
PI = arb.pi(); SQPI = PI.sqrt(); S = arb(2) ** (arb(-2) / 3)
ED = DELTA.exp(); E2D = (2 * DELTA).exp(); EMD = (-DELTA).exp()

def fbounds(lo, hi):
    """Upper bounds of |f'|, |f''|, |f'''| on [lo, hi] (lo > 0); erfc and exp(-pi r^2) are decreasing."""
    ec = (SQPI * lo).erfc(); e = (-PI * lo * lo).exp()
    b1 = ec / lo ** 2 + 2 * e / lo
    b2 = 2 * ec / lo ** 3 + 4 * e / lo ** 2 + 4 * PI * e
    b3 = 6 * ec / lo ** 4 + 12 * e / lo ** 3 + 8 * PI * e / lo + 8 * PI ** 2 * hi * e
    return b1, b2, b3

def real_term(xn, coset):
    c = 1 if coset else 0
    lo = EMD * xn - c * DELTA
    hi = ED * xn + c * DELTA
    assert lo > 0
    b1, b2, b3 = fbounds(lo, hi)
    D1 = b1; D2 = b2 + b1 / lo; D3 = b3 + 6 * (b2 / lo + b1 / lo ** 2)
    # |r'| <= e^delta |x| |tau| + c |v| <= sqrt(e^{2delta}|x|^2 + c) (Cauchy-Schwarz, |tau|^2 + |v|^2 = 1)
    r1 = (ED * ED * xn * xn + c).sqrt(); r2 = ED * xn; r3 = ED * xn
    return D3 * r1 ** 3 + 3 * D2 * r1 * r2 + D1 * r3

def recip_term(qn):
    Qlo = (-2 * DELTA).exp() * qn * qn; Qhi = E2D * qn * qn
    e = (-PI * Qlo).exp()
    h0 = e / Qlo
    h1 = e * (PI / Qlo + 1 / Qlo ** 2)
    h2 = e * (PI ** 2 / Qlo + 2 * PI / Qlo ** 2 + 2 / Qlo ** 3)
    h3 = e * (PI ** 3 / Qlo + 3 * PI ** 2 / Qlo ** 2 + 6 * PI / Qlo ** 3 + 6 / Qlo ** 4)
    Q1 = 2 * E2D * qn * qn; Q2 = 4 * E2D * qn * qn; Q3 = 8 * E2D * qn * qn
    H0 = h0; H1 = h1 * Q1; H2 = h2 * Q1 ** 2 + h1 * Q2; H3 = h3 * Q1 ** 3 + 3 * h2 * Q1 * Q2 + h1 * Q3
    # phi' = 2pi(q'.u + q.v) <= 2pi e^d|q0|(d|tau| + |v|) <= 2pi e^d|q0| sqrt(d^2+1);
    # phi'' = 2pi(q''.u + 2q'.v) <= 2pi e^d|q0|(d + 2|tau||v|) <= 2pi e^d|q0|(d + 1);
    # phi''' = 2pi(q'''.u + 3q''.v) <= 2pi e^d|q0|(d + 3 tau^2|v|) <= 2pi e^d|q0|(d + 2/sqrt(3))
    p1 = 2 * PI * ED * qn * (DELTA ** 2 + 1).sqrt(); p2 = 2 * PI * ED * qn * (DELTA + 1)
    p3 = 2 * PI * ED * qn * (DELTA + 2 / arb(3).sqrt())
    C0 = arb(2); C1 = p1; C2 = p1 ** 2 + p2; C3 = p1 ** 3 + 3 * p1 * p2 + p3
    return (C0 * H3 + 3 * C1 * H2 + 3 * C2 * H1 + C3 * H0) / (2 * PI)

def tail(R, h):
    # for rho >= 9 and delta <= 0.01 every summand above is <= 1e6 rho^6 exp(-0.9 pi rho^2) (see README)
    tot = arb(0)
    for j in range(80):
        rho = arb(R) + j
        tot += (2 * (rho + 1) / h + 1) ** 3 * 10 ** 6 * rho ** 6 * (-arb('0.9') * PI * rho * rho).exp()
    return tot

def main():
    assert DELTA <= arb('0.01')
    REPS = {'H': (Fr(1, 2), Fr(0), Fr(0)), 'N1': (Fr(1, 4), Fr(1, 4), Fr(0))}
    B = int(R1 / 0.62996) + 2
    print(f"delta = {DELTA.str(6)}, mu = {MU.str(12)}, explicit radius {R1}")
    res = {}
    for name, k0 in REPS.items():
        M3 = arb(0)
        for m in itertools.product(range(-B, B + 1), repeat=3):
            if m == (0, 0, 0) or not (m[0] % 2 == m[1] % 2 == m[2] % 2):
                continue
            xn = S * arb(m[0] ** 2 + m[1] ** 2 + m[2] ** 2).sqrt()
            if not xn < R1:
                continue
            coset = (Fr(m[0]) * k0[0] + Fr(m[1]) * k0[1] + Fr(m[2]) * k0[2]).denominator != 1
            M3 += real_term(xn, coset)
        Bq = int(4 * R1 * 0.62996) + 2
        for j in itertools.product(range(-Bq, Bq + 1), repeat=3):
            if j == (0, 0, 0) or (j[0] + j[1] + j[2]) % 2:
                continue
            kq = tuple(Fr(c, 4) for c in j)
            inD = lambda k: all((2 * c).denominator == 1 for c in k) and sum(k).denominator == 1
            if not (inD(kq) or inD(tuple(a - b for a, b in zip(kq, k0)))):
                continue
            qn = arb(j[0] ** 2 + j[1] ** 2 + j[2] ** 2).sqrt() / (4 * S)
            if not qn < R1:
                continue
            M3 += recip_term(qn)
        M3 += tail(R1 - 1e-6, S) + tail(R1 - 1e-6, 1 / (4 * S))
        rad = 3 * MU / M3
        print(f"{name}: M3 <= {arb(M3.upper()).str(8, radius=False)};  3 mu / M3 = {rad.str(8)};  "
              f"certified neighbourhood radius r* = min(delta, 3mu/M3) = {(rad if rad < DELTA else DELTA).str(6)}")
        res[name] = (M3, rad)
    return res

if __name__ == '__main__':
    main()
