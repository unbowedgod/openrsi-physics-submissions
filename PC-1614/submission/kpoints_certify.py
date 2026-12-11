"""Certify D(k) > 0 (positive definite) for every k in (1/m)Lambda^* \\ Lambda^*, all 2 <= m <= M (python-flint arb).

D(k) is the dynamical matrix of the unit-density bcc one-component plasma (unit mass and charge), Ewald with
alpha = sqrt(pi):
  D(k) = sum_{R in Lambda\\0} Hess f(R) (1 - cos 2 pi k.R) + 4 pi sum_{g in Lambda^*, k+g != 0} P(k+g) exp(-pi|k+g|^2)
         - 4 pi sum_{g in Lambda^*\\0} P(g) exp(-pi |g|^2),   f(r) = erfc(sqrt(pi) r)/r,  P(v) = v v^T/|v|^2.
For the two-point class this is 2 H_uu (checked in R1/R2). For an m-point configuration near BCC with period lattice
L0 (index m in Lambda), the Hessian of the energy per charge in the chart (strain t; displacements u_2..u_m, u_1 = 0)
is the strain block (R1) plus, on the displacement part, the form sum_{k in L0^*/Lambda^*, k != 0} m |u~(k)|^2_D(k)
(Bloch decomposition), so it is positive definite iff D(k) > 0 for every nonzero k in L0^*/Lambda^*. Every such k
lies in (1/m)Lambda^*.

Integer units: Lambda = s Lambda_int, Lambda_int = {m in Z^3 : m1 = m2 = m3 mod 2}, s = 2^(-2/3);
Lambda_int^* = {k in (1/2)Z^3 : k1+k2+k3 in Z}; physical k = k_int / s.  (1/m)Lambda_int^* = {j/(2m) : j in Z^3, sum j even}.
D(k) depends only on k mod Lambda^*, and D(gk) = g D(k) g^T for g in O_h, so one representative per O_h-orbit
(|.| then sorted descending, after reduction mod Lambda_int^*) is evaluated; the reduction is done in exact rationals.

Usage: python -I kpoints_certify.py M [R_cut] [prec]   -> kpoints_M.json, prints summary
"""
import sys, itertools, json, time
from fractions import Fraction as Fr
from flint import arb, ctx

M = int(sys.argv[1]) if len(sys.argv) > 1 else 12
MLO = int(sys.argv[4]) if len(sys.argv) > 4 else 2
R_CUT = float(sys.argv[2]) if len(sys.argv) > 2 else 5.5
ctx.prec = int(sys.argv[3]) if len(sys.argv) > 3 else 128

PI = arb.pi(); SQPI = PI.sqrt(); S = arb(2) ** (arb(-2) / 3)

def in_dual_int(k):
    return all((2 * c).denominator == 1 for c in k) and sum(k).denominator == 1

# reduce k mod Lambda_int^* to a short representative, then canonicalise under O_h
GAMMAS = [g for g in itertools.product([Fr(x, 2) for x in range(-4, 5)], repeat=3) if in_dual_int(g)]
def canon(k):
    k = tuple(c - (c.numerator // c.denominator) for c in k)      # mod Z^3 (Z^3 is in Lambda_int^*), now in [0,1)
    best = None
    for g in GAMMAS:
        v = tuple(a - b for a, b in zip(k, g))
        n2 = sum(c * c for c in v)
        key = (n2, tuple(sorted((abs(c) for c in v), reverse=True)))
        if best is None or key < best:
            best = key
    return best[1]

def kset(M, mlo=2):
    """Representatives of all classes in (1/m)Lambda_int^* / Lambda_int^*, m in [mlo, M], up to O_h, taken in the
    irreducible wedge W = {kx >= ky >= kz >= 0, kx + ky <= 1/2} of the bcc Brillouin zone (every class has an O_h image
    plus Lambda_int^* translate there, and that image is again of the form j/(2m) with sum(j) even)."""
    seen = {}
    for m in range(mlo, M + 1):
        for jx in range(0, m + 1):
            for jy in range(0, min(jx, m - jx) + 1):
                for jz in range(0, jy + 1):
                    if (jx + jy + jz) % 2 or (jx, jy, jz) == (0, 0, 0):
                        continue
                    k = (Fr(jx, 2 * m), Fr(jy, 2 * m), Fr(jz, 2 * m))
                    if in_dual_int(k):
                        continue
                    if k in seen or any(in_dual_int(tuple(mm * c for c in k)) for mm in range(2, mlo)):
                        continue
                    seen[k] = m
    return seen

def tail_bound(R, h):
    tot = arb(0)
    for j in range(0, 60):
        rho = arb(R) + j
        tot += (2 * (rho + 1) / h + 1) ** 3 * 100 * rho ** 4 * (-PI * rho * rho).exp()
    return tot + 2 * (-(arb(R) + 60) ** 2).exp()

def setup(R):
    B = int(R / 0.62996) + 2
    real = []
    for m in itertools.product(range(-B, B + 1), repeat=3):
        if m == (0, 0, 0) or not (m[0] % 2 == m[1] % 2 == m[2] % 2):
            continue
        if (m[0] ** 2 + m[1] ** 2 + m[2] ** 2) * 2 ** (-4 / 3) >= R * R:
            continue
        x = [S * c for c in m]
        r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2]; r = r2.sqrt()
        e = (-PI * r2).exp(); ec = (SQPI * r).erfc()
        f1 = -ec / r2 - 2 * e / r; f2 = 2 * ec / (r2 * r) + 4 * e / r2 + 4 * PI * e
        rh = [c / r for c in x]
        Hf = [[f2 * rh[i] * rh[j] + (f1 / r) * ((1 if i == j else 0) - rh[i] * rh[j]) for j in range(3)] for i in range(3)]
        real.append((m, Hf))
    # gamma in Lambda_int^*: 2 gamma = jg in Z^3 with sum(jg) even
    Bg = int(2 * (R + 2) * 0.62996) + 3
    gam = [jg for jg in itertools.product(range(-Bg, Bg + 1), repeat=3) if sum(jg) % 2 == 0]
    C0 = [[arb(0)] * 3 for _ in range(3)]
    for jg in gam:
        if jg == (0, 0, 0):
            continue
        v = [arb(c) / (2 * S) for c in jg]
        n2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
        if n2 >= R * R:
            continue
        w = 4 * PI * (-PI * n2).exp() / n2
        for i in range(3):
            for j in range(3):
                C0[i][j] += w * v[i] * v[j]
    return real, gam, C0

def Dk(k, real, gam, C0, R, err):
    D = [[-C0[i][j] for j in range(3)] for i in range(3)]
    for m, Hf in real:
        ph = 2 * (k[0] * m[0] + k[1] * m[1] + k[2] * m[2])     # k.m in units of pi*... : cos(2 pi k.m) = cos(pi * ph)
        c = 1 - (arb(ph.numerator) / ph.denominator).cos_pi()
        for i in range(3):
            for j in range(3):
                D[i][j] += c * Hf[i][j]
    for jg in gam:
        vi = [Fr(jg[i], 2) + k[i] for i in range(3)]
        if vi == [0, 0, 0]:
            continue
        n2i = sum(c * c for c in vi)
        if float(n2i) * 2 ** (4 / 3) >= R * R:
            continue
        v = [arb(c.numerator) / c.denominator / S for c in vi]
        n2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
        w = 4 * PI * (-PI * n2).exp() / n2
        for i in range(3):
            for j in range(3):
                D[i][j] += w * v[i] * v[j]
    pm = arb(0, err.upper())
    return [[D[i][j] + pm for j in range(3)] for i in range(3)]

def ldl3(D):
    A = [[D[i][j].union(D[j][i]) for j in range(3)] for i in range(3)]
    piv = []
    for kk in range(3):
        d = A[kk][kk]
        piv.append(d)
        if not d > 0:
            return piv, False
        for i in range(kk + 1, 3):
            l = A[i][kk] / d
            for j in range(kk + 1, 3):
                A[i][j] = A[i][j] - l * A[kk][j]
    return piv, True

def main():
    import numpy as np
    t0 = time.time()
    ks = kset(M, MLO)
    print(f"M={M}: {len(ks)} O_h-classes of k in union_(2<=m<=M) (1/m)Lambda^* \\ Lambda^*  (enumeration {time.time()-t0:.1f}s)")
    real, gam, C0 = setup(R_CUT)
    # errors: real tail (h = s) + reciprocal tail for the shifted lattice (h = 1/(2s)) + C0 tail (h = 1/(2s))
    err = tail_bound(R_CUT - 1e-6, S) + 2 * tail_bound(R_CUT - 1e-6, 1 / (2 * S))
    print(f"R_cut={R_CUT}, prec={ctx.prec}, real terms={len(real)}, entry error bound={err.str(3, radius=False)}")
    out = []
    allok = True
    worst = (1e9, None); worst_ratio = (1e9, None)
    for idx, (k, m) in enumerate(sorted(ks.items(), key=lambda t: (t[1], t[0]))):
        D = Dk(k, real, gam, C0, R_CUT, err)
        piv, ok = ldl3(D)
        Dm = np.array([[float(D[i][j].mid()) for j in range(3)] for i in range(3)])
        ev = np.linalg.eigvalsh(Dm)
        # certified lower bound: LDL of D - mu I, mu = 0.999999 * numerical min eigenvalue
        mu = arb(ev[0] * 0.999999)
        piv2, ok2 = ldl3([[D[i][j] - (mu if i == j else 0) for j in range(3)] for i in range(3)])
        q2 = float(sum(c * c for c in k)) * 2 ** (4 / 3)
        allok = allok and ok and ok2
        if ev[0] < worst[0]:
            worst = (ev[0], k, m)
        if ev[0] / q2 < worst_ratio[0]:
            worst_ratio = (ev[0] / q2, k, m)
        out.append({"k_int": [str(c) for c in k], "m_min": m, "eig": [float(e) for e in ev],
                    "pd_certified": ok, "lambda_min_lower": float(mu.mid()) if ok2 else None})
        if not (ok and ok2):
            print("FAILED at", k, m, ev)
    print(f"all {len(ks)} classes certified positive definite: {allok}  ({time.time()-t0:.1f}s)")
    print(f"smallest eigenvalue: {worst[0]:.10f} at k_int={tuple(str(c) for c in worst[1])} (m={worst[2]})")
    print(f"smallest eigenvalue/|k|^2: {worst_ratio[0]:.10f} at k_int={tuple(str(c) for c in worst_ratio[1])} (m={worst_ratio[2]})")
    with open(f"kpoints_m{MLO}-{M}.json", "w") as fh:
        json.dump({"M": M, "m_lo": MLO, "R_cut": R_CUT, "prec": ctx.prec, "n_classes": len(ks), "all_certified": allok,
                   "points": out}, fh)

if __name__ == "__main__":
    main()
