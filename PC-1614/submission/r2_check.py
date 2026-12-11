"""R2: independent numerical cross-check of the R1 Hessian (mpmath only; no python-flint, no shared code).

Differences from R1:
  * general m-point Ewald energy with structure factor |S(k)|^2 (not the specialised two-point formula),
  * a different Ewald splitting parameter (alpha = 1.2 instead of sqrt(pi)); the energy is alpha-independent,
  * lattice points enumerated from a basis matrix via the inverse Gram rows (no use of the BCC parity structure),
  * period-lattice bases found by an integer search, not written by hand,
  * second derivatives by central finite differences of the energy at 60 digits (no analytic derivative formulas),
  * the displacement block is compared with the textbook OCP dynamical matrix D(k)/2 computed with alpha = 1.0.

Usage: python -I r2_check.py <rep-name|all>
"""
import sys, itertools, json
import mpmath as mp

mp.mp.dps = 40
ALPHA = mp.mpf('1.2')
S = mp.mpf(2) ** (mp.mpf(-2) / 3)

def expm_sym(eps):
    # exp of a symmetric 3x3 matrix by Taylor series (entries tiny here; 60 terms is far more than enough)
    E = mp.eye(3); term = mp.eye(3)
    for n in range(1, 60):
        term = term * eps / n
        E = E + term
    return E

def enum(Bm, R, shift=None):
    """All vectors B n + shift (n integer) with |.| < R."""
    Binv = Bm ** -1
    bounds = [int(mp.ceil(R * mp.norm(Binv[i, :].T, 2))) + 2 for i in range(3)]
    out = []
    sh = shift if shift is not None else mp.matrix([0, 0, 0])
    for n in itertools.product(*[range(-b, b + 1) for b in bounds]):
        v = Bm * mp.matrix(n) + sh
        if mp.norm(v, 2) < R:
            out.append(v)
    return out

class EwaldSets:
    """Fixed index sets (chosen on the unstrained geometry with a margin), so that the truncated energy is a
    smooth function of the chart parameters and finite differences see no set changes."""
    def __init__(self, B0, xs0, alpha=ALPHA, Rr=None, Rk=None):
        self.alpha = alpha
        self.Rr = Rr or mp.mpf(11) / alpha
        self.Rk = Rk or 2 * alpha * mp.mpf(11)
        m = len(xs0)
        self.real = {}
        for i in range(m):
            for j in range(m):
                d = xs0[j] - xs0[i]
                Binv = B0 ** -1
                bounds = [int(mp.ceil((self.Rr + 1) * mp.norm(Binv[r, :].T, 2))) + 2 for r in range(3)]
                lst = []
                for n in itertools.product(*[range(-b, b + 1) for b in bounds]):
                    v = B0 * mp.matrix(n) + d
                    rv = mp.norm(v, 2)
                    if rv < self.Rr + 1 and rv > mp.mpf('1e-30'):
                        lst.append(n)
                self.real[(i, j)] = lst
        Bk0 = (B0 ** -1).T
        bounds = [int(mp.ceil((self.Rk / (2 * mp.pi) + 1) * mp.norm(B0[:, r], 2))) + 2 for r in range(3)]
        self.rec = []
        for n in itertools.product(*[range(-b, b + 1) for b in bounds]):
            if n == (0, 0, 0):
                continue
            q = Bk0 * mp.matrix(n)
            if 2 * mp.pi * mp.norm(q, 2) < self.Rk + 1:
                self.rec.append(n)

def ewald_energy(Bm, xs, sets):
    """Energy per charge (sum over the other charges), density m/|det B|, general m-point Ewald."""
    alpha = sets.alpha
    m = len(xs)
    V = abs(mp.det(Bm))
    b = [[Bm[r, c] for c in range(3)] for r in range(3)]
    real = mp.mpf(0)
    for (i, j), lst in sets.real.items():
        d = [xs[j][r] - xs[i][r] for r in range(3)]
        for n in lst:
            v0 = b[0][0] * n[0] + b[0][1] * n[1] + b[0][2] * n[2] + d[0]
            v1 = b[1][0] * n[0] + b[1][1] * n[1] + b[1][2] * n[2] + d[1]
            v2 = b[2][0] * n[0] + b[2][1] * n[1] + b[2][2] * n[2] + d[2]
            r = mp.sqrt(v0 * v0 + v1 * v1 + v2 * v2)
            real += mp.erfc(alpha * r) / r
    Bk = 2 * mp.pi * (Bm ** -1).T
    c = [[Bk[r, cc] for cc in range(3)] for r in range(3)]
    rec = mp.mpf(0)
    for n in sets.rec:
        k = [c[r][0] * n[0] + c[r][1] * n[1] + c[r][2] * n[2] for r in range(3)]
        k2 = k[0] * k[0] + k[1] * k[1] + k[2] * k[2]
        ph = [k[0] * x[0] + k[1] * x[1] + k[2] * x[2] for x in xs]
        Sre = sum(mp.cos(p) for p in ph); Sim = sum(mp.sin(p) for p in ph)
        rec += (Sre ** 2 + Sim ** 2) * mp.exp(-k2 / (4 * alpha ** 2)) / k2
    return real / m + 4 * mp.pi / (m * V) * rec - 2 * alpha / mp.sqrt(mp.pi) - mp.pi * m / (V * alpha ** 2)

def dyn_matrix(Bm, kvec, alpha=mp.mpf(1)):
    """Textbook OCP dynamical matrix (unit mass, unit charge) of the Bravais lattice B Z^3, density 1/|det B|."""
    n = 1 / abs(mp.det(Bm))
    D = mp.zeros(3, 3)
    for R in enum(Bm, mp.mpf(13) / alpha):
        r = mp.norm(R, 2)
        if r < mp.mpf('1e-30'):
            continue
        # Hess of psi(r) = erfc(alpha r)/r
        e = mp.exp(-(alpha * r) ** 2); ec = mp.erfc(alpha * r)
        p1 = -ec / r ** 2 - 2 * alpha / mp.sqrt(mp.pi) * e / r
        p2 = 2 * ec / r ** 3 + 4 * alpha / mp.sqrt(mp.pi) * e / r ** 2 + 4 * alpha ** 3 / mp.sqrt(mp.pi) * e
        c = 1 - mp.cos((kvec.T * R)[0])
        for i in range(3):
            for j in range(3):
                D[i, j] += c * (p2 * R[i] * R[j] / r ** 2 + p1 / r * ((1 if i == j else 0) - R[i] * R[j] / r ** 2))
    Bk = 2 * mp.pi * (Bm ** -1).T
    for G in enum(Bk, 2 * alpha * 13):
        for sgn, vec in ((1, G + kvec), (-1, G)):
            v2 = (vec.T * vec)[0]
            if v2 < mp.mpf('1e-30'):
                continue
            w = sgn * 4 * mp.pi * n * mp.exp(-v2 / (4 * alpha ** 2)) / v2
            for i in range(3):
                for j in range(3):
                    D[i, j] += w * vec[i] * vec[j]
    return D

def sym_basis():
    r2 = mp.sqrt(2); r6 = mp.sqrt(6)
    E = []
    M = mp.zeros(3, 3); M[0, 0] = 1 / r2; M[1, 1] = -1 / r2; E.append(M)
    M = mp.zeros(3, 3); M[0, 0] = 1 / r6; M[1, 1] = 1 / r6; M[2, 2] = -2 / r6; E.append(M)
    for (i, j) in [(0, 1), (0, 2), (1, 2)]:
        M = mp.zeros(3, 3); M[i, j] = 1 / r2; M[j, i] = 1 / r2; E.append(M)
    return E
EB = sym_basis()

REPS = {'H': (mp.mpf(1) / 2, 0, 0), 'N1': (mp.mpf(1) / 4, mp.mpf(1) / 4, 0), 'N2': (mp.mpf(1) / 4, -mp.mpf(1) / 4, 0),
        'N3': (mp.mpf(1) / 4, 0, mp.mpf(1) / 4), 'N4': (mp.mpf(1) / 4, 0, -mp.mpf(1) / 4),
        'N5': (0, mp.mpf(1) / 4, mp.mpf(1) / 4), 'N6': (0, mp.mpf(1) / 4, -mp.mpf(1) / 4)}

def frac_is_int(x):
    return abs(x - mp.nint(x)) < mp.mpf('1e-40')

def period_basis(k0):
    """Integer search: a basis of L0 = {m in Lambda_int : k0.m in Z} (covolume 8 in integer units) and a0."""
    cand = [m for m in itertools.product(range(-2, 3), repeat=3)
            if m != (0, 0, 0) and m[0] % 2 == m[1] % 2 == m[2] % 2]
    inL0 = [m for m in cand if frac_is_int(sum(k0[i] * m[i] for i in range(3)))]
    inL0.sort(key=lambda m: (sum(c * c for c in m), m))
    a0 = sorted([m for m in cand if not frac_is_int(sum(k0[i] * m[i] for i in range(3)))],
                key=lambda m: (sum(c * c for c in m), m))[0]
    for trip in itertools.combinations(inL0, 3):
        d = mp.det(mp.matrix(trip).T)
        if abs(abs(d) - 8) < mp.mpf('1e-30'):
            return mp.matrix(trip).T * S, mp.matrix(a0) * S
    raise RuntimeError('no basis')

def energy_chart(B0, a0, theta, sets):
    t = theta[:5]; u = mp.matrix(theta[5:])
    eps = mp.zeros(3, 3)
    for a in range(5):
        eps += t[a] * EB[a]
    M = expm_sym(eps)
    return ewald_energy(M * B0, [mp.matrix([0, 0, 0]), M * a0 + u], sets)

def fd_hessian(B0, a0, h=mp.mpf('1e-9')):
    n = 8
    z = [mp.mpf(0)] * n
    sets = EwaldSets(B0, [mp.matrix([0, 0, 0]), a0])
    E0 = energy_chart(B0, a0, z, sets)
    cache = {}
    def Ev(i, si, j=None, sj=0):
        key = (i, si, j, sj)
        if key not in cache:
            th = list(z); th[i] += si * h
            if j is not None:
                th[j] += sj * h
            cache[key] = energy_chart(B0, a0, th, sets)
        return cache[key]
    H = mp.zeros(n, n); G = [None] * n
    for i in range(n):
        ep, em = Ev(i, 1), Ev(i, -1)
        G[i] = (ep - em) / (2 * h)
        H[i, i] = (ep - 2 * E0 + em) / h ** 2
        for j in range(i):
            v = (Ev(i, 1, j, 1) - Ev(i, 1, j, -1) - Ev(i, -1, j, 1) + Ev(i, -1, j, -1)) / (4 * h * h)
            H[i, j] = v; H[j, i] = v
    return E0, G, H

def main():
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    names = list(REPS) if which == 'all' else which.split(',')
    res = {}
    for name in names:
        k0 = REPS[name]
        B0, a0 = period_basis(k0)
        E0, G, H = fd_hessian(B0, a0)
        # textbook dynamical matrix at k = 2 pi k0 / s on the BCC lattice
        Bbcc = mp.matrix([[-1, 1, 1], [1, -1, 1], [1, 1, -1]]).T * S
        kvec = 2 * mp.pi * mp.matrix(k0) / S
        D = dyn_matrix(Bbcc, kvec)
        ev = mp.eigsy(H)[0]
        res[name] = {'E0': mp.nstr(E0, 30), 'grad_max': mp.nstr(max(abs(g) for g in G), 5),
                     'H': [[mp.nstr(H[i, j], 22) for j in range(8)] for i in range(8)],
                     'eig': [mp.nstr(e, 18) for e in ev],
                     'D_half': [[mp.nstr(D[i, j] / 2, 22) for j in range(3)] for i in range(3)]}
        print(f"== R2 {name}: L0 basis (integer units) cols, a0 = {[mp.nstr(c / S, 3) for c in a0]}")
        print("  E(BCC) =", mp.nstr(E0, 30), "  max|grad| =", mp.nstr(max(abs(g) for g in G), 5))
        print("  eigenvalues of FD Hessian:", ", ".join(mp.nstr(e, 15) for e in ev))
        print("  H_uu (FD):     ", [[mp.nstr(H[5 + i, 5 + j], 15) for j in range(3)] for i in range(3)])
        print("  D(k0)/2 (alpha=1):", [[mp.nstr(D[i, j] / 2, 15) for j in range(3)] for i in range(3)])
        print("  max |H_tu| (FD) =", mp.nstr(max(abs(H[a, 5 + i]) for a in range(5) for i in range(3)), 5))
        sys.stdout.flush()
    with open(f"r2_result_{which.replace(',', '_')}.json", "w") as fh:
        json.dump(res, fh, indent=1)

if __name__ == '__main__':
    main()
