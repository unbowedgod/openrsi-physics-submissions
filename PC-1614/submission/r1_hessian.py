"""R1: certified Hessian of the two-point periodic Coulomb energy at BCC (python-flint arb).

Energy per charge at density 1 (cell lattice L of covolume 2, points {0, a}), Ewald with alpha = sqrt(pi):
  E(L,a) = -3 + sum'_{p in L} f(|p|) + sum_{p in L} f(|p+a|)
              + (1/(2 pi)) sum_{q in L*\\0} (1 + cos(2 pi q.a)) g(|q|),
  f(r) = erfc(sqrt(pi) r)/r,   g(q) = exp(-pi q^2)/q^2.
Chart: L = exp(eps) L0, eps = sum_a t_a E_a (symmetric traceless, Frobenius-orthonormal), a = exp(eps) a0 + u.
At eps = 0, u = 0 the configuration is the unit-density BCC lattice Lambda = s * Lambda_int,
s = 2^(-2/3), Lambda_int = {m in Z^3 : m1 = m2 = m3 mod 2}.  L0 = {x in Lambda : k0.x in Z} for one of the
7 classes k0 in (1/2)Lambda* / Lambda*, and the coset L0 + a0 = {x in Lambda : k0.x in Z + 1/2}.

Outputs: interval enclosures of E(BCC), the gradient, and the 8x8 Hessian for each of the 7 representations,
with rigorous tail bounds; interval LDL^T certificate of positive definiteness and a certified lower bound on
the smallest eigenvalue.

Usage: python -I r1_hessian.py [R_cut] [prec_bits]
"""
import sys, itertools, json, math
from fractions import Fraction as Fr
from flint import arb, arb_mat, ctx

R_CUT = float(sys.argv[1]) if len(sys.argv) > 1 else 6.5
ctx.prec = int(sys.argv[2]) if len(sys.argv) > 2 else 256

PI = arb.pi()
SQPI = PI.sqrt()
S = arb(2) ** (arb(-2) / 3)          # s = 2^(-2/3): Lambda = s * Lambda_int
S2 = S * S

# Frobenius-orthonormal basis of symmetric traceless 3x3 matrices (exact rationals times 1/sqrt(2), 1/sqrt(6))
def basis():
    r2 = arb(2).sqrt(); r6 = arb(6).sqrt()
    Z = lambda: [[arb(0)] * 3 for _ in range(3)]
    E = []
    M = Z(); M[0][0] = 1 / r2; M[1][1] = -1 / r2; E.append(M)
    M = Z(); M[0][0] = 1 / r6; M[1][1] = 1 / r6; M[2][2] = -2 / r6; E.append(M)
    for (i, j) in [(0, 1), (0, 2), (1, 2)]:
        M = Z(); M[i][j] = 1 / r2; M[j][i] = 1 / r2; E.append(M)
    return E
EB = basis()
NT = 5

def matvec(M, v):
    return [M[i][0] * v[0] + M[i][1] * v[1] + M[i][2] * v[2] for i in range(3)]
def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
def matmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(3)), arb(0)) for j in range(3)] for i in range(3)]
# symmetrised products (E_a E_b + E_b E_a)/2
SYM2 = [[None] * NT for _ in range(NT)]
for a in range(NT):
    for b in range(NT):
        P = matmul(EB[a], EB[b]); Q = matmul(EB[b], EB[a])
        SYM2[a][b] = [[(P[i][j] + Q[i][j]) / 2 for j in range(3)] for i in range(3)]

# f and derivatives (r > 0)
def f_derivs(r):
    e = (-PI * r * r).exp()
    ec = (SQPI * r).erfc()
    f0 = ec / r
    f1 = -ec / (r * r) - 2 * e / r
    f2 = 2 * ec / (r * r * r) + 4 * e / (r * r) + 4 * PI * e
    return f0, f1, f2

# h(Q) = exp(-pi Q)/Q and derivatives in Q
def h_derivs(Q):
    e = (-PI * Q).exp()
    h0 = e / Q
    h1 = -e * (PI / Q + 1 / (Q * Q))
    h2 = e * (PI * PI / Q + 2 * PI / (Q * Q) + 2 / (Q * Q * Q))
    return h0, h1, h2

# ---------- rigorous tail bound ----------
# All real-space points lie in s Z^3, all reciprocal points in (1/(4s)) Z^3.
# #{x in hZ^3 : |x| < rho} <= (2 rho/h + 1)^3.
# Every summand in every Hessian / gradient / energy entry with |x| >= 1.2 is bounded in absolute value by
# B(rho) = 100 rho^4 exp(-pi rho^2), which is decreasing for rho >= 1.2 (see README for the derivation).
def tail_bound(R, h):
    tot = arb(0)
    for j in range(0, 60):
        rho = arb(R) + j
        cnt = (2 * (rho + 1) / h + 1) ** 3
        tot += cnt * 100 * rho ** 4 * (-PI * rho * rho).exp()
    # j >= 60: rho >= R + 60 > 60: cnt * B(rho) <= exp(-rho^2) and sum_{j>=60} exp(-(R+j)^2) <= 2 exp(-(R+60)^2)
    tot += 2 * (-(arb(R) + 60) ** 2).exp()
    return tot

# ---------- representations: 7 classes k0 in (1/2)Lambda_int^* / Lambda_int^* ----------
# Lambda_int^* = {k in (1/2)Z^3 : k1+k2+k3 in Z}; (1/2)Lambda_int^* = {k in (1/4)Z^3 : sum in (1/2)Z}.
def in_dual_int(k):  # k: tuple of Fractions
    return all((2 * c).denominator == 1 for c in k) and sum(k).denominator == 1
REPS = {
    'H  k0=(1/2,0,0)':   (Fr(1, 2), Fr(0), Fr(0)),
    'N1 k0=(1/4,1/4,0)':  (Fr(1, 4), Fr(1, 4), Fr(0)),
    'N2 k0=(1/4,-1/4,0)': (Fr(1, 4), Fr(-1, 4), Fr(0)),
    'N3 k0=(1/4,0,1/4)':  (Fr(1, 4), Fr(0), Fr(1, 4)),
    'N4 k0=(1/4,0,-1/4)': (Fr(1, 4), Fr(0), Fr(-1, 4)),
    'N5 k0=(0,1/4,1/4)':  (Fr(0), Fr(1, 4), Fr(1, 4)),
    'N6 k0=(0,1/4,-1/4)': (Fr(0), Fr(1, 4), Fr(-1, 4)),
}
# sanity: the 7 classes are distinct and nonzero mod Lambda_int^*
_ks = list(REPS.values())
for i, a in enumerate(_ks):
    assert not in_dual_int(a)
    assert in_dual_int(tuple(2 * c for c in a))
    for b in _ks[:i]:
        assert not in_dual_int(tuple(x - y for x, y in zip(a, b)))

def real_points(R):
    """Integer vectors m in Lambda_int with s|m| < R (float test with margin; the tail starts at R - 1e-6)."""
    B = int(R / 0.62996) + 2
    pts = []
    for m in itertools.product(range(-B, B + 1), repeat=3):
        if not (m[0] % 2 == m[1] % 2 == m[2] % 2):
            continue
        if m == (0, 0, 0):
            continue
        if (m[0] ** 2 + m[1] ** 2 + m[2] ** 2) * 2 ** (-4 / 3) < R * R:
            pts.append(m)
    return pts

def recip_points(R):
    """Integer vectors j with k = j/4 in (1/2)Lambda_int^*, k != 0, |k|/s < R."""
    B = int(4 * R * 0.62996) + 2
    pts = []
    for j in itertools.product(range(-B, B + 1), repeat=3):
        if j == (0, 0, 0) or (j[0] + j[1] + j[2]) % 2 != 0:
            continue
        if (j[0] ** 2 + j[1] ** 2 + j[2] ** 2) / 16 * 2 ** (4 / 3) < R * R:
            pts.append(j)
    return pts

def hessian_for(k0, RP, KP, R):
    n = NT + 3
    H = [[arb(0)] * n for _ in range(n)]
    G = [arb(0)] * n
    En = arb(-3)
    # --- real space ---
    for m in RP:
        x = [S * m[0], S * m[1], S * m[2]]
        r2 = dot(x, x); r = r2.sqrt()
        f0, f1, f2 = f_derivs(r)
        rh = [c / r for c in x]
        En += f0
        coset = (Fr(m[0]) * k0[0] + Fr(m[1]) * k0[1] + Fr(m[2]) * k0[2]).denominator != 1
        # Hess of f(|r|) wrt r: f2 rh rh^T + (f1/r)(I - rh rh^T); grad: f1 rh
        Hf = [[f2 * rh[i] * rh[j] + (f1 / r) * ((1 if i == j else 0) - rh[i] * rh[j]) for j in range(3)] for i in range(3)]
        gf = [f1 * c for c in rh]
        dr = [matvec(EB[a], x) for a in range(NT)]
        if coset:
            dr += [[arb(1) if i == j else arb(0) for i in range(3)] for j in range(3)]
            nd = n
        else:
            nd = NT
        for a in range(nd):
            G[a] += dot(gf, dr[a])
            Hd = matvec(Hf, dr[a])
            for b in range(nd):
                val = dot(dr[b], Hd)
                if a < NT and b < NT:
                    val += dot(gf, matvec(SYM2[a][b], x))
                H[a][b] += val
    # --- reciprocal space ---
    for j in KP:
        kq = (Fr(j[0], 4), Fr(j[1], 4), Fr(j[2], 4))
        if in_dual_int(kq):
            sig = 1
        elif in_dual_int(tuple(a - b for a, b in zip(kq, k0))):
            sig = -1
        else:
            continue  # not in L0^*
        q = [arb(j[0]) / (4 * S), arb(j[1]) / (4 * S), arb(j[2]) / (4 * S)]
        Q = dot(q, q)
        h0, h1, h2 = h_derivs(Q)
        coef = (1 + sig) / (2 * PI)     # (1/(2pi)) (1 + cos(2 pi q.a0)), cos = sig exactly
        En += coef * h0
        # strain derivatives of g(|exp(-eps) q|) = h(Q(eps)), Q = q^T exp(-2 eps) q
        dQ = [-2 * dot(q, matvec(EB[a], q)) for a in range(NT)]
        for a in range(NT):
            G[a] += coef * h1 * dQ[a]
            for b in range(NT):
                d2Q = 4 * dot(q, matvec(SYM2[a][b], q))
                H[a][b] += coef * (h2 * dQ[a] * dQ[b] + h1 * d2Q)
        # u derivatives: (1/(2pi)) cos(phi) h, phi = 2 pi q0.a0 + 2 pi q.u, q = exp(-eps) q0
        # d/du: -(1/2pi) sin(phi) 2pi q h = 0 at u=0 (sin(pi * integer) = 0 exactly)
        # d2/du du: -(1/2pi) cos(phi) (2pi)^2 q q^T h = -2 pi sig q q^T h
        # d2/du dt: -(1/2pi)[sin(phi) d2phi/dudt h + cos(phi) dphi/du dphi/dt h + sin(phi) dphi/du dh/dt]; dphi/dt = 0 at u=0,
        #   sin(phi) = 0  -> exactly 0
        for i in range(3):
            for k in range(3):
                H[NT + i][NT + k] += -2 * PI * sig * q[i] * q[k] * h0
    # tails (every entry; all summands bounded by B(rho) beyond the cut)
    tr = tail_bound(R - 1e-6, S)
    tk = tail_bound(R - 1e-6, 1 / (4 * S))
    err = tr + tk
    pm = arb(0, err.upper())
    En += pm
    G = [g + pm for g in G]
    H = [[H[a][b] + pm for b in range(n)] for a in range(n)]
    return En, G, H

def ldl_pd(H, shift=arb(0)):
    """Interval LDL^T of H - shift*I. Returns list of pivots; all > 0 certifies every symmetric matrix in the
    enclosure (minus shift) is positive definite."""
    n = len(H)
    A = [[H[i][j] - (shift if i == j else 0) for j in range(n)] for i in range(n)]
    # symmetrise the enclosure: use the union of A[i][j] and A[j][i]
    for i in range(n):
        for j in range(i):
            u = A[i][j].union(A[j][i]); A[i][j] = u; A[j][i] = u
    piv = []
    for k in range(n):
        d = A[k][k]
        if not d > 0:
            piv.append(d); return piv, False
        piv.append(d)
        for i in range(k + 1, n):
            l = A[i][k] / d
            for j in range(k + 1, n):
                A[i][j] = A[i][j] - l * A[k][j]
    return piv, True

def mid(x):
    return float(x.mid())

def main():
    import numpy as np
    R = R_CUT
    RP = real_points(R); KP = recip_points(R)
    print(f"R1: R_cut={R}, prec={ctx.prec} bits, real points={len(RP)}, reciprocal candidates={len(KP)}")
    print("tail bound per entry:", (tail_bound(R - 1e-6, S) + tail_bound(R - 1e-6, 1 / (4 * S))).str(5, radius=False))
    out = {}
    allok = True
    for name, k0 in REPS.items():
        En, G, H = hessian_for(k0, RP, KP, R)
        n = len(H)
        Hm = np.array([[mid(H[i][j]) for j in range(n)] for i in range(n)])
        ev = np.linalg.eigvalsh((Hm + Hm.T) / 2)
        piv, ok = ldl_pd(H)
        # certified lower bound on lambda_min: LDL of H - mu I with mu slightly below numerical lambda_min
        mu = arb(ev[0] * (1 - 1e-12))
        piv2, ok2 = ldl_pd(H, mu)
        maxrad = max(float(H[i][j].rad()) for i in range(n) for j in range(n))
        gmax = max(abs(G[i]).upper() for i in range(n))
        tu = max(abs(H[a][NT + i]).upper() for a in range(NT) for i in range(3))
        print(f"\n== {name}")
        print("  E(BCC) =", En.str(25))
        print("  |grad| entries <=", arb(gmax).str(3, radius=False), "  (all contain 0:", all(0 in g for g in G), ")")
        print("  |H_tu| entries <=", arb(tu).str(3, radius=False))
        print("  max entry radius:", f"{maxrad:.2e}")
        print("  H_tt (mid):"); [print("   ", " ".join(f"{Hm[i][j]: .15f}" for j in range(NT))) for i in range(NT)]
        print("  H_uu (mid):"); [print("   ", " ".join(f"{Hm[NT+i][NT+j]: .15f}" for j in range(3))) for i in range(3)]
        print("  tr H_uu =", (H[NT][NT] + H[NT+1][NT+1] + H[NT+2][NT+2]).str(20), " (2 pi =", (2 * PI).str(20), ")")
        print("  eigenvalues (numerical, of midpoint):", " ".join(f"{e:.12f}" for e in ev))
        print("  interval LDL^T of H: all pivots > 0:", ok, " min pivot lower bound:", f"{min(float(p.lower()) for p in piv):.6e}")
        print(f"  certified lambda_min(H) > {float(mu.mid()):.12f}:", ok2)
        allok = allok and ok and ok2 and all(0 in g for g in G)
        out[name] = {"E_BCC": En.str(25), "eig_mid": [float(e) for e in ev], "pd_certified": ok,
                     "lambda_min_lower": float(mu.mid()) if ok2 else None,
                     "H_mid": Hm.tolist(), "H_str": [[H[i][j].mid().str(30, radius=False) for j in range(n)] for i in range(n)], "max_entry_radius": maxrad, "grad_contains_zero": all(0 in g for g in G)}
    print("\nALL 7 REPRESENTATIONS CERTIFIED POSITIVE DEFINITE:", allok)
    with open("r1_result.json", "w") as fh:
        json.dump({"R_cut": R, "prec": ctx.prec, "reps": out, "all_ok": allok}, fh, indent=1)

if __name__ == "__main__":
    main()
