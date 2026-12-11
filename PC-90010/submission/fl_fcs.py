"""PC-90010: Fermi-liquid counting statistics of the symmetric SU(2) Kondo dot.

Independent route to the O((T/T_K)^2) current/noise: Golden-rule rates computed
*microscopically* from the Nozieres FL Hamiltonian (elastic alpha1, interaction phi1),
with the lead-index bookkeeping enumerated by code, then tilted-Fermi counting.
Units: hbar=k_B=1, h=2*pi, particle cumulants (problem convention).
Checks: MLR PRL 100,036604 Eqs.(5),(6),(9)-(11) at delta0=pi/2 (unchanged by erratum
PRL 102,139902 for SU(2)); MMvDZ PRB 2015 c_T, c_V; Gogolin-Komnik T=0 law;
exact Levitov-Lesovik for the elastic part; #419 g(A) and C4/C2.
Run: python -I fl_fcs.py   (sympy + mpmath, <100 MB, ~1 min on 1 core)
"""
import itertools
import sympy as sp
import mpmath as mp

V, T, k, A, a, r, w, y = sp.symbols('V T k A alpha r w y', positive=True)
pi = sp.pi
coth = lambda x: sp.cosh(x) / sp.sinh(x)
OK = []


def check(name, cond):
    OK.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


# ---------- 1. phase-space integrals (closed forms, checked by quadrature) ----------
# one-body: int e^2 [f(e-V/2)-f(e+V/2)] de = V(V^2+4pi^2T^2)/12
# two-body: P(w) = int p(u)p(w-u) du, p(u)=u/(1-e^{-u/T}), = w(w^2+4pi^2T^2)/(6(1-e^{-w/T}))
mp.mp.dps = 30
f = lambda e, mu, t: 1 / (mp.exp((e - mu) / t) + 1)
for Vn, Tn in [(0.7, 1.0), (3.0, 0.4)]:
    num = mp.quad(lambda e: e**2 * (f(e, Vn / 2, Tn) - f(e, -Vn / 2, Tn)), [-mp.inf, 0, mp.inf])
    check(f'one-body integral V={Vn},T={Tn}', abs(num - Vn * (Vn**2 + 4 * mp.pi**2 * Tn**2) / 12) < 1e-14)
pfun = lambda u, t: t if u == 0 else u / (1 - mp.exp(-u / t))
for wn, Tn in [(1.3, 1.0), (-2.0, 0.5)]:
    num = mp.quad(lambda u: pfun(u, Tn) * pfun(wn - u, Tn), [-mp.inf, min(0, wn), max(0, wn), mp.inf])
    check(f'pair convolution w={wn},T={Tn}',
          abs(num - wn * (wn**2 + 4 * mp.pi**2 * Tn**2) / (6 * (1 - mp.exp(-wn / Tn)))) < 1e-14)

P = lambda W: W * (W**2 + 4 * pi**2 * T**2) / (6 * (1 - sp.exp(-W / T)))  # forward pair phase space

# ---------- 2. microscopic rates from H_FL ----------
# b = (a_L + a_R)/sqrt2 (incoming L/R scattering states at the unitary point).
# H_alpha = -(alpha1/2pi) sum (e+e') b^dag b  -> backscatter prob alpha1^2 e^2 per spin.
# H_phi   = (phi1/pi) :n_up n_dn:  -> each b^dag b' = (1/2) sum_{ab} a^dag_a a_b.
# a^dag_R a_L backscatters +1 (charge removed from L->R flow), a^dag_L a_R: -1.
mu = {'L': V / 2, 'R': -V / 2}
c = {('R', 'L'): 1, ('L', 'R'): -1, ('L', 'L'): 0, ('R', 'R'): 0}
phi = r * a  # phi1 = r*alpha1 ; Kondo limit r=1 (Wilson ratio R = 1+r = 2)


def rates(Vv):
    """R[j] = total rate of processes backscattering net j particles (j=-2..2), j!=0."""
    R = {}
    # elastic one-body, both spins: 2 * int de/2pi alpha^2 e^2 f_b(1-f_a)
    # its net is all we need for the tilted generator because elastic rates at energy e
    # carry Fermi factors f_L(1-f_R) vs f_R(1-f_L); keep them as functions of the bias.
    # inelastic: enumerate (alpha,beta) per spin.
    for (s1, s2) in itertools.product(c, c):
        j = c[s1] + c[s2]
        if j == 0:
            continue
        D1 = mu[s1[0]] - mu[s1[1]]  # mu_out - mu_in for spin up pair
        D2 = mu[s2[0]] - mu[s2[1]]
        amp2 = (phi / pi / 4)**2      # |(phi1/pi)(1/2)(1/2)|^2
        rate = 2 * pi * amp2 * P(-(D1 + D2)).subs(V, Vv)
        R[j] = R.get(j, 0) + rate
    return R


Rint = rates(V)
# elastic contribution expressed as a rate pair at j=+-1 with the one-body Fermi weights
# int e^2 f_L(1-f_R) de = (one-body)/(1-e^{-V/T}) by detailed balance at fixed energy
el_net = 2 * a**2 / (2 * pi) * V * (V**2 + 4 * pi**2 * T**2) / 12
Rp = {1: Rint[1] + el_net / (1 - sp.exp(-V / T)), 2: Rint[2]}
Rm = {1: Rint[-1] + el_net * sp.exp(-V / T) / (1 - sp.exp(-V / T)), 2: Rint[-2]}
D = {j: sp.simplify(sp.expand(sp.simplify((Rp[j] - Rm[j]).rewrite(sp.exp)))) for j in (1, 2)}
for j in (1, 2):
    check(f'detailed balance R{j}+/R{j}- = e^(jV/T)', sp.simplify(Rp[j] / Rm[j] - sp.exp(j * V / T)) == 0)
D1_expect = (a**2 + phi**2) / (12 * pi) * V * (V**2 + 4 * pi**2 * T**2)
D2_expect = phi**2 / (6 * pi) * V * (V**2 + pi**2 * T**2)
check('D1 = (a1^2+phi1^2) V(V^2+4pi^2T^2)/(12pi)', sp.simplify(D[1] - D1_expect) == 0)
check('D2 = phi1^2 V(V^2+pi^2T^2)/(6pi)', sp.simplify(D[2] - D2_expect) == 0)

# ---------- 3. tilted counting generator ----------
# weighting incoming configs by e^{kQ0} tilts mu_L->mu_L+kT, mu_R->mu_R-kT, i.e. V->V+2kT
Vk = V + 2 * k * T
L0 = 2 * T / (2 * pi) * (k**2 + k * V / T)
dL = sum(Rp[j].subs(V, Vk) * (sp.exp(-j * k) - 1) + Rm[j].subs(V, Vk) * (sp.exp(j * k) - 1) for j in (1, 2))
Lk = L0 + dL
I = sp.simplify(sp.diff(Lk, k).subs(k, 0))
S = sp.simplify(sp.diff(Lk, k, 2).subs(k, 0))
Ib = D1_expect + 2 * D2_expect
check('I = 2V/h - (D1+2D2)', sp.simplify(I - (V / pi - Ib)) == 0)
S419 = 4 * T / (2 * pi) + D1_expect * coth(V / (2 * T)) + 4 * D2_expect * coth(V / T) - 4 * T * sp.diff(Ib, V)
check('S = #419 formula (D1 coth + 4 D2 coth - 4T dIb/dV)', sp.simplify((S - S419).rewrite(sp.exp)) == 0)

# FL transport coefficients (MMvDZ 2015): G/G0 = 1 - c_T T^2 - c_V V^2 with
# c_T = pi^2(a^2+2phi^2)/3, c_V = (a^2+5phi^2)/4 ; Kondo: a=phi=pi/(4T_K)
G0 = 1 / pi
lin = sp.limit(sp.diff(I, V), V, 0)
check('c_T = pi^2(a1^2+2phi1^2)/3', sp.simplify(1 - lin / G0 - pi**2 * (a**2 + 2 * phi**2) * T**2 / 3) == 0)
cV = sp.simplify(-sp.diff(sp.limit(I, T, 0) / G0, V, 3).subs(V, 0) / 6 * 3)
check('c_V = (a1^2+5phi1^2)/4', sp.simplify(cV - (a**2 + 5 * phi**2) / 4) == 0)
TK = sp.Symbol('T_K', positive=True)
check('Kondo c_T = pi^4/16, c_V = 3pi^2/32 (a=pi/(4T_K))',
      sp.simplify((pi**2 * 3 * a**2 / 3).subs(a, pi / (4 * TK)) * TK**2 - pi**4 / 16) == 0
      and sp.simplify((6 * a**2 / 4).subs(a, pi / (4 * TK)) * TK**2 - 3 * pi**2 / 32) == 0)

# ---------- 4. MLR Eqs. (5),(6),(9)-(11), SU(2), delta0=pi/2, alpha2=phi2=0 ----------
# their S_MLR = 2 e^2 x (our variance rate); their alpha1/T_K = our a; N=2, alpha1=(N-1)phi1 => r=1
N, d0 = 2, pi / 2
T0, R0 = sp.sin(d0)**2, 1 - sp.sin(d0)**2
h = 2 * pi
F1, F2 = coth(V / T), coth(V / (2 * T))
S0 = 2 * N / h * (T0 * R0 * V * F2 + 2 * T * T0**2)
W1 = T / 2 * (V**2 + 4 * pi**2 * T**2 / 3)
W2 = V / 12 * F2 * (V**2 + 4 * pi**2 * T**2)
A1 = a**2 * (sp.cos(2 * d0) + 2 * sp.sin(2 * d0)**2 - 1)
A2 = a**2 * sp.cos(4 * d0)
dSe = 2 * N / h * (W1 * A1 + W2 * A2)
SP = 2 / h * N * (N - 1) * a**2
G1 = V / 6 * (V**2 + pi**2 * T**2)
G2 = V / 12 * (V**2 + 4 * pi**2 * T**2)
G3 = T * (5 * V**2 + sp.Rational(8, 3) * pi**2 * T**2)
dSi1 = SP * (G1 * ((2 * sp.cos(4 * d0) + 2) * F1 - 2 * sp.sin(2 * d0)**2 * F2) + G2 * F2 * sp.cos(2 * d0)**2
             + sp.Rational(2, 3) * sp.sin(2 * d0)**2 * pi**2 * T**3 + G3 * sp.sin(d0)**2 * sp.cos(2 * d0))
dSi2 = 2 * SP * (N - 1) * T0 * R0 * V**2 * (V / 2 * F2 + T)
dSm = -SP * V**2 * T * T0 * R0 * 4  # phi2=0
S_MLR = S0 + dSe + dSi1 + dSi2 + dSm
check('S (r=1) == S_MLR/2 identically', sp.simplify((S.subs(r, 1) - S_MLR / 2).rewrite(sp.exp)) == 0)

# ---------- 5. elastic part vs exact Levitov-Lesovik, T(e)=cos^2(alpha1 e), O(alpha1^2) ----------
mp.mp.dps = 25


def LL_el(kn, Vn, Tn):   # O(a^2) coefficient of the exact LL generator, 2 spins
    def X(e):
        fl, fr = f(e, Vn / 2, Tn), f(e, -Vn / 2, Tn)
        return fl * (1 - fr) * (mp.e**kn - 1) + fr * (1 - fl) * (mp.e**-kn - 1)
    return 2 / (2 * mp.pi) * mp.quad(lambda e: -e**2 * X(e) / (1 + X(e)), [-mp.inf, 0, mp.inf])


def count_el(kn, Vn, Tn):  # tilted counting with elastic rates only
    Vt = Vn + 2 * kn * Tn
    g = 2 / (2 * mp.pi) * mp.quad(lambda e: e**2 * f(e, Vt / 2, Tn) * (1 - f(e, -Vt / 2, Tn)), [-mp.inf, 0, mp.inf])
    gm = 2 / (2 * mp.pi) * mp.quad(lambda e: e**2 * f(e, -Vt / 2, Tn) * (1 - f(e, Vt / 2, Tn)), [-mp.inf, 0, mp.inf])
    return g * (mp.e**-kn - 1) + gm * (mp.e**kn - 1)


for kn, Vn, Tn in [(0.3, 0.5, 1.0), (-0.8, 2.0, 0.7), (1.1, 0.0, 1.0)]:
    check(f'elastic counting == Levitov-Lesovik k={kn},V={Vn},T={Tn}',
          abs(LL_el(kn, Vn, Tn) - count_el(kn, Vn, Tn)) < 1e-14)
# perfect-transmission generator is exactly L0 (cumulants >2 vanish)
for kn, Vn in [(0.4, 1.3), (-1.2, 0.2)]:
    num = 2 / (2 * mp.pi) * mp.quad(lambda e: mp.log(1 + f(e, Vn / 2, 1) * (1 - f(e, -Vn / 2, 1)) * (mp.e**kn - 1)
                                                + f(e, -Vn / 2, 1) * (1 - f(e, Vn / 2, 1)) * (mp.e**-kn - 1)),
                                    [-mp.inf, 0, mp.inf])
    check(f'unitary L0 exact k={kn}', abs(num - 2 / (2 * mp.pi) * (kn**2 + kn * Vn)) < 1e-14)

# ---------- 6. Gogolin-Komnik T=0 law: C_n / (2 I_bs) = (-1)^n (1+2^n)/6 (Kondo r=1) ----------
dL0 = sp.limit(dL.subs(r, 1), T, 0)
Ibs = Ib.subs(r, 1).subs(T, 0)
check('GK T=0 cumulants n=1..6',
      all(sp.simplify(sp.diff(dL0, k, n).subs(k, 0) / Ibs - (-1)**n * (1 + 2**n) / sp.Integer(3)) == 0
          for n in range(1, 7)))
check('e*/e = S_b/I_b = 5/3 at T=0', sp.simplify(sp.diff(dL0, k, 2).subs(k, 0) / Ibs - sp.Rational(5, 3)) == 0)

# ---------- 7. uncertainty ratios at O(y^2), y=T/T_K, A=V/T ----------
sub = {V: A * T, a: pi / (4 * TK)}
eps = sp.Symbol('eps', positive=True)  # bookkeeping for 1/T_K^2
Qcl = (A / 2) * S / I
Qcl_s = sp.series(sp.simplify(Qcl.subs(sub).subs(TK, T / y)), y, 0, 3).removeO()
g_r = sp.simplify((Qcl_s - 1) / (pi**2 * y**2))
g419 = (-12 * pi**2 - 30 * A**2 + A * (4 * pi**2 + A**2) * coth(A / 2) + 4 * A * (pi**2 + A**2) * coth(A)) / 192
check('Q_cl = 1 + pi^2 y^2 g(A), g == #419 (r=1)', sp.simplify((g_r.subs(r, 1) - g419).rewrite(sp.exp)) == 0)
# equilibrium cumulants
C2 = sp.diff(Lk, k, 2).subs(k, 0).subs(V, 0)
C2 = sp.limit(sp.diff(Lk, k, 2).subs(k, 0), V, 0)
C4 = sp.limit(sp.diff(dL, k, 4).subs(k, 0), V, 0)
ratio = sp.series(sp.simplify((C4 / C2).subs(a, pi / (4 * TK)).subs(TK, T / y)), y, 0, 3).removeO()
cr = sp.simplify(ratio / y**2)
print('C4/C2 / y^2 (general r = phi1/alpha1):', sp.factor(cr))
check('C4/C2 = pi^2(pi^2-12)/8 y^2 at r=1 (#419)', sp.simplify(cr.subs(r, 1) - pi**2 * (pi**2 - 12) / 8) == 0)
print('C4/C2 coefficient r=1:', sp.N(cr.subs(r, 1), 12), ' r=0 (U=0):', sp.N(cr.subs(r, 0), 12))
rr = sp.solve(sp.Eq(cr, 0), r)
print('C4 sign change at r =', rr, [sp.N(x, 12) for x in rr])

# coherent ratio Q_K = Q_cl sinh(A/2)/(A/2): leading-order threshold, uniform in A
mp.mp.dps = 30
gnum = sp.lambdify(A, g419, 'mpmath')
ycrit = lambda An: mp.sqrt((1 - (An / 2) / mp.sinh(An / 2)) / (mp.pi**2 * -gnum(An)))
yc0 = 2 / (mp.pi * mp.sqrt(12 - mp.pi**2))
grid = [mp.mpf(i) / 50 for i in range(1, 150)]
yvals = [ycrit(x) for x in grid]
print('y_c(A->0) =', mp.nstr(yc0, 12), '; min over grid A in (0,3) =', mp.nstr(min(yvals), 12),
      'at A =', mp.nstr(grid[yvals.index(min(yvals))], 4))
check('y_c(A) increasing on grid, inf at A->0 = 2/(pi sqrt(12-pi^2))',
      all(yvals[i] < yvals[i + 1] for i in range(len(yvals) - 1)) and abs(ycrit(mp.mpf('1e-6')) - yc0) < 1e-8)
check('1+2 C4/C2 = 0 at the same y_c', abs(1 + 2 * float(sp.N(cr.subs(r, 1))) * float(yc0)**2) < 1e-12)

# certified unique zero of g on (3.0084635, 3.0084636) by interval arithmetic
iv = mp.iv
iv.dps = 40
def g_iv(x):
    cth = lambda u: (iv.exp(2 * u) + 1) / (iv.exp(2 * u) - 1)
    return (-12 * iv.pi**2 - 30 * x**2 + x * (4 * iv.pi**2 + x**2) * cth(x / 2)
            + 4 * x * (iv.pi**2 + x**2) * cth(x))
lo, hi = g_iv(iv.mpf('3.00846356')), g_iv(iv.mpf('3.00846358'))
check('g(3.00846356) < 0 < g(3.00846358) (interval)', lo.b < 0 and hi.a > 0)

print('\nSUMMARY', sum(o for _, o in OK), '/', len(OK), 'passed')
assert all(o for _, o in OK)

# ---------- 8. uniform-in-A leading-order threshold ----------
# H(A) = 1 - z/sinh z + (4/(12-pi^2)) g(A), z=A/2.  Q_K^LO(A, y_c0) - 1 = (sinh z/z) * H(A).
# H = c4 A^4 + c6 A^6 + ..., c4 = (96-5pi^2)/(5760(12-pi^2)) > 0; certify H > 0 on [0.3, A*]
Hs = 1 - (A / 2) / sp.sinh(A / 2) + 4 / (12 - pi**2) * g419
ser = sp.series(Hs, A, 0, 11).removeO()
cs = {n: sp.simplify(ser.coeff(A, n)) for n in (2, 4, 6, 8, 10)}
check('H: A^2 coefficient vanishes, c4 = (96-5pi^2)/(5760(12-pi^2)) > 0',
      cs[2] == 0 and sp.simplify(cs[4] - (96 - 5 * pi**2) / (5760 * (12 - pi**2))) == 0 and cs[4] > 0)
print('H Taylor coefficients c4..c10:', [sp.N(cs[n], 6) for n in (4, 6, 8, 10)])
check('series bound on (0,0.3]: c4 - |c6|0.09 - |c8|0.0081 - |c10|0.000729 > 0',
      float(cs[4] - abs(cs[6]) * 0.09 - abs(cs[8]) * 0.0081 - abs(cs[10]) * 0.000729) > 0)
iv.dps = 30
def H_iv(x):
    cth = lambda u: (iv.exp(2 * u) + 1) / (iv.exp(2 * u) - 1)
    z = x / 2
    gg = (-12 * iv.pi**2 - 30 * x**2 + x * (4 * iv.pi**2 + x**2) * cth(x / 2)
          + 4 * x * (iv.pi**2 + x**2) * cth(x)) / 192
    return 1 - z * 2 / (iv.exp(z) - iv.exp(-z)) + 4 / (12 - iv.pi**2) * gg
lo_, hi_, n_ok, stack = mp.mpf('0.3'), mp.mpf('3.00846358'), 0, []
stack = [(lo_ + (hi_ - lo_) * i / 400, lo_ + (hi_ - lo_) * (i + 1) / 400) for i in range(400)]
bad = False
while stack:
    u, v = stack.pop()
    val = H_iv(iv.mpf([u, v]))
    if val.a > 0:
        n_ok += 1
    elif v - u < mp.mpf('1e-7'):
        bad = True; break
    else:
        m = (u + v) / 2; stack += [(u, m), (m, v)]
check(f'H > 0 on [0.3, A*] (interval, {n_ok} boxes)', not bad)
print('=> at leading FL order Q_K > 1 for every A>0 iff y < y_c0 = 2/(pi sqrt(12-pi^2)) =', mp.nstr(yc0, 15))
print('\nFINAL', sum(o for _, o in OK), '/', len(OK), 'passed')
assert all(o for _, o in OK)
