"""R2 red-team: independent numerical re-check of a PC-1325 certificate, using only mpmath and the Fourier side.

Does NOT use the real-space formulas (9)-(11) of tracker #327 that certify.py relies on.  Instead:
  1. F(u) <= 1: dense sampling of u in [0,1] (plus the exact endpoint values F(1)=F'(1)=0).
  2. L via the Fourier side:  f(0) = (2 pi^2)^-1 int fhat k^2 dk = 4 a int_0^inf F(sinc^2 z) z^-2 dz,
     int f = fhat(0) = (4 pi^2 a^4 / 9) F''(1);  L = f(0) - int f.
  3. f(r) by numerical radial Fourier inversion f(r) = (4 a^2 / r) int_0^inf F(sinc^2 z) sin(z r / a) z^-3 dz,
     compared with the closed form (pi a/(3 s)) sum_l c_l H_{2l}(s), s = r/a (only to cross-check the closed form),
     and sign checked on a grid.
  4. B_BCC independently: B = E_FCC(2) / (2 pi^2), E = Epstein zeta of the unit-covolume FCC lattice at s=2,
     by a direct lattice sum with an integral tail correction; also SC and FCC patterns for context.
Usage: python -I r2_check.py cert.json
"""
import sys, json, math
from fractions import Fraction as Fr
import mpmath as mp

mp.mp.dps = 80


def load(path):
    c = json.load(open(path))
    J = c['J']
    beta = [Fr(b) for b in c['beta']]
    a = Fr(c['a'])
    # Bernstein -> monomial
    cl = [Fr(0)] * (J + 1)
    for j in range(J + 1):
        for l in range(j, J + 1):
            cl[l] += beta[j] * math.comb(J, j) * math.comb(J - j, l - j) * (-1)**(l - j)
    return J, a, cl


def F(cl, u):
    s = mp.mpf(0)
    for c in reversed(cl):
        s = s * u + mp.mpf(c.numerator) / c.denominator
    return s


def sinc2(z):
    if z == 0:
        return mp.mpf(1)
    return (mp.sin(z) / z)**2


def main(path):
    J, a, cl = load(path)
    am = mp.mpf(a.numerator) / a.denominator
    out = {}
    # 1. Fourier constraint
    us = [mp.mpf(i) / 20000 for i in range(20001)]
    Fmax = max(F(cl, u) for u in us)
    out['F_max_sampled'] = float(Fmax)
    out['F(1)'] = float(F(cl, 1))
    Fp1 = sum(l * c for l, c in enumerate(cl)); Fpp1 = sum(l * (l - 1) * c for l, c in enumerate(cl))
    out['F_prime(1)_exact'] = str(Fp1)
    # 2. L via Fourier side
    g = lambda z: F(cl, sinc2(z)) / z**2 if z != 0 else mp.mpf(0)
    Z = 400 * mp.pi
    I = mp.quad(g, mp.linspace(0, Z, 801), method='gauss-legendre')
    F0 = F(cl, 0); F1d0 = mp.mpf(cl[1].numerator) / cl[1].denominator
    tail = F0 / Z + F1d0 / (6 * Z**3)   # int_Z^inf F0/z^2 + F'(0) sin^2 z / z^4 (avg 1/2) ; higher terms O(Z^-5)
    f0 = 4 * am * (I + tail)
    intf = 4 * mp.pi**2 * am**4 / 9 * (mp.mpf(Fpp1.numerator) / Fpp1.denominator)
    out['f0_fourier'] = float(f0); out['int_f'] = float(intf); out['L_fourier_side'] = float(f0 - intf)
    # 3. real-space values by Fourier inversion vs closed form
    def H(n, s):
        tot = mp.mpf(0)
        for p in range(n // 2):
            t = n - 2 * p - s
            if t > 0:
                tot += (-1)**p * math.comb(n, p) * t**(n + 2)
        return 6 * tot / (2**(n - 1) * math.factorial(n + 2))
    rows = []
    for s in [0.5, 1, 2, 4, 8]:
        if s >= 2 * J:
            continue
        r = am * s
        closed = mp.pi * am / (3 * s) * sum(mp.mpf(c.numerator) / c.denominator * H(2 * l, mp.mpf(s)) for l, c in enumerate(cl) if l >= 1)
        h = lambda z: F(cl, sinc2(z)) * mp.sin(z * r / am) / z**3 if z != 0 else mp.mpf(0)
        Zr = 300 * mp.pi
        inv = 4 * am**2 / r * mp.quad(h, mp.linspace(0, Zr, 1201), method='gauss-legendre')
        rows.append(dict(s=s, f_closed=float(closed), f_fourier=float(inv), diff=float(abs(closed - inv))))
    out['real_space_crosscheck'] = rows
    # 4. BCC independently: B_BCC = E_FCC(2)/(2 pi^2), Ewald split of |m|^-4 = int_0^inf t e^{-t|m|^2} dt at t0
    def ewald_fcc(t0, n=6):
        sc = mp.mpf(2)**(-mp.mpf(1)/3)          # FCC (even-sum integer triples) scaled to covolume 1
        direct = mp.mpf(0); recip = mp.mpf(0)
        for x in range(-n, n+1):
            for y in range(-n, n+1):
                for z in range(-n, n+1):
                    if (x or y or z):
                        if (x+y+z) % 2 == 0:
                            q = (x*x+y*y+z*z)*sc**2
                            direct += mp.exp(-t0*q)*(1+t0*q)/q**2
                        # dual of unit FCC is unit BCC: integer triples all even or all odd, scaled
                        if (x % 2 == y % 2 == z % 2):
                            G = 2*mp.pi*mp.sqrt(x*x+y*y+z*z)*(mp.mpf(2)**(-mp.mpf(2)/3))
                            recip += 2*mp.sqrt(t0)*mp.exp(-G**2/(4*t0)) - mp.sqrt(mp.pi)*G*mp.erfc(G/(2*mp.sqrt(t0)))
        return direct + 2*mp.pi**1.5*mp.sqrt(t0) - t0**2/2 + mp.pi**1.5*recip
    E_a = ewald_fcc(mp.pi); E_b = ewald_fcc(mp.pi*mp.mpf(3)/2)
    out['B_BCC_ewald_t0=pi'] = float(E_a/(2*mp.pi**2)); out['B_BCC_ewald_t0=1.5pi'] = float(E_b/(2*mp.pi**2))
    out['ratio_L_over_BBCC'] = float((f0 - intf) / (E_a / (2 * mp.pi**2)))
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main(sys.argv[1])
