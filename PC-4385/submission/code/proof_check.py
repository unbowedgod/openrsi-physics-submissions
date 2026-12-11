"""Symbolic check of each step of the all-order proof with GENERIC truncated series (degree <= N).

Step 0: M1 and T1 are (up to overall factors) the normalised equations of colours tr(23)tr(1465), tr(14)tr(23)tr(56).
Step 1: d/ds M1 at s=0  ==  S(a,c)[(a+c)tau(a+c) - a tau(a) - c tau(c)] - (a d_a + c d_c) S(a,c),  tau = d_s T(0,.).
Step 2: if S = exp(Psi(a+c) - Psi(a) - Psi(c)) then M1 <=> (a+c)R(s,a+c) = a R(s,a) + c R(s,c), R = T/S.
Step 3: T1 at x2=0 equals x1 D(x3,x1)[h(x1)-h(x1+x3)] - x3 D(x1,x3)[h(x3)-h(x1+x3)]; its O(x3) term is
        -x1 h'(x1) - h(x1)(1-h(x1)) (times x3).
"""
import sympy as sp
from master import all_equations, x1, x2, x3, g2, k2
from normal import S, D, normalize, canonical_args

N = 7
s, a, c, t, y = sp.symbols('s a c t y')

def gen_sym_S(name):   # symmetric, S(p,0)=1 : 1 + p q * sym poly
    cs, poly = [], 0
    for i in range(N - 1):
        for j in range(i, N - 1 - i):
            v = sp.Symbol(f'{name}{i}_{j}'); cs.append(v)
            poly += v * (a**i*c**j + (a**j*c**i if i != j else 0))
    return sp.Lambda((a, c), 1 + a*c*poly), cs

def gen_T(name):       # T(p,q) with T(0,q)=1, T(p,0)=1, T(p,q)=T(p,-p-q): 1 + p q (p+q) * P(p, q(p+q))
    poly = 0
    for i in range(N):
        for j in range(N):
            if 3 + i + 2*j <= N:
                poly += sp.Symbol(f'{name}{i}_{j}') * s**i * (t*(s+t))**j
    return sp.Lambda((s, t), 1 + s*t*(s+t)*poly)

def trunc(expr, vars_, deg):
    P = sp.Poly(sp.expand(expr), *vars_)
    return sum(cf * sp.prod([v**e for v, e in zip(vars_, m)]) for m, cf in P.terms() if sum(m) <= deg)

if __name__ == '__main__':
    eqs = all_equations()
    # Step 0: identify M1, T1
    M1 = lambda Dd, Ss: (x2+x3)*Dd(x1, x2+x3)*Ss(x2, x3) - x2*Dd(x1, x2)*Ss(x3, x1+x2) - x3*Dd(x1, x3)*Ss(x2, x1+x3)
    T1 = lambda Dd: ((x1+x2)*Dd(x1, x2)*Dd(x3, x1+x2) - x1*Dd(x3, x1)*Dd(x1+x3, x2)
                     - (x2+x3)*Dd(x1, x2+x3)*Dd(x3, x2) + x3*Dd(x1, x3)*Dd(x1+x3, x2))
    em = sp.numer(normalize(eqs[((2, 3), (1, 4, 6, 5))])); et = sp.numer(normalize(eqs[((1, 4), (2, 3), (5, 6))]))
    cz = lambda z: canonical_args(sp.expand(z))
    print('Step0 M1 ratio:', sp.simplify(cz(em) / cz(M1(D, S))), '  T1 ratio:', sp.simplify(cz(et) / cz(T1(D))))
    # Step 1 with generic series
    Sg, _ = gen_sym_S('p'); Tg = gen_T('q')
    m1 = (a+c)*Tg(s, a+c)*Sg(a, c) - a*Tg(s, a)*Sg(c, s+a) - c*Tg(s, c)*Sg(a, s+c)
    lhs = sp.diff(m1, s).subs(s, 0)
    tau = sp.Lambda(y, sp.diff(Tg(s, y), s).subs(s, 0))
    rhs = Sg(a, c)*((a+c)*tau(a+c) - a*tau(a) - c*tau(c)) - (a*sp.diff(Sg(a, c), a) + c*sp.diff(Sg(a, c), c))
    print('Step1 identity residual (should be 0):', sp.expand(lhs - rhs))
    # tau even: tau(y) - tau(-y)
    print('Step1 tau even (T(s,t)=T(s,-s-t) => tau(y)=tau(-y)):', sp.expand(tau(y) - tau(-y)) == 0)
    # Step 2: cocycle S -> M1 equivalent to additive relation for R = T/S
    Psi = sp.Function('Psi'); R = sp.Function('R')
    Sc = lambda p, q: sp.exp(Psi(p + q) - Psi(p) - Psi(q))
    Tc = lambda p, q: R(p, q)*Sc(p, q)
    m1c = (a+c)*Tc(s, a+c)*Sc(a, c) - a*Tc(s, a)*Sc(c, s+a) - c*Tc(s, c)*Sc(a, s+c)
    omega = sp.exp(Psi(s+a+c) - Psi(s) - Psi(a) - Psi(c))
    print('Step2 residual (should be 0):', sp.simplify(sp.expand(m1c/omega) - ((a+c)*R(s, a+c) - a*R(s, a) - c*R(s, c))))
    # Step 3: T1 at x2 = 0 with D(0,.)=1, h(p)=D(p,0)=D(p,-p)
    Dg = sp.Function('Dg'); h = sp.Function('h')
    def Dsp(p, q):
        p, q = sp.expand(sp.sympify(p).subs(x2, 0)), sp.expand(sp.sympify(q).subs(x2, 0))
        return 1 if p == 0 else (h(p) if q == 0 or sp.expand(p + q) == 0 else Dg(p, q))
    expr = T1(Dsp).subs(x2, 0)
    target = (x1*Dg(x3, x1)*(h(x1) - h(x1+x3)) - x3*Dg(x1, x3)*(h(x3) - h(x1+x3)))
    print('Step3 specialisation residual:', sp.simplify(expr - target))
    hs = sp.Function('hh')
    # generic series h, Dg with Dg(0,q)=1, Dg(p,0)=h(p); order-x3 term
    hc = sp.symbols('h1:%d' % (N + 1)); hser = sp.Lambda(y, 1 + sum(hc[k-1]*y**k for k in range(1, N + 1)))
    dc = {(i, j): sp.Symbol(f'd{i}_{j}') for i in range(1, N) for j in range(1, N) if i + j <= N}
    Dser = sp.Lambda((s, t), hser(s) + sum(v*s**i*t**j for (i, j), v in dc.items()))
    lhs3 = x1*Dser(x3, x1)*(hser(x1) - hser(x1+x3)) - x3*Dser(x1, x3)*(hser(x3) - hser(x1+x3))
    o1 = sp.expand(lhs3).coeff(x3, 1)
    ric = -x1*sp.diff(hser(x1), x1) - hser(x1)*(1 - hser(x1))
    print('Step3 O(x3) term minus Riccati (should be 0 up to degree N):', trunc(o1 - ric, [x1], N))
    sol = sp.Lambda(y, 1/(1 + hc[0]*y))
    print('Step3 h = 1/(1+b s) solves s h\' = h(h-1):', sp.simplify(y*sp.diff(sol(y), y) - sol(y)*(sol(y) - 1)) == 0)
