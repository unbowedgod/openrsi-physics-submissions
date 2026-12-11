"""Driver: high-precision IPM + rounding + exact negative-point search + cutting planes.

Usage: python run.py J D a eps rpu prec iters [tag]
"""
import sys, os, json, math, time
from fractions import Fraction as Fr
import flint
from flint import arb, arb_mat, fmpq, fmpq_poly
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hp


def pieces_from_beta(beta_q, J):
    T = hp.bern_to_mono(J)
    c = [sum(beta_q[j] * T[l][j] for j in range(J + 1)) for l in range(J + 1)]
    Q = {}
    for kap in range(2, 2 * J + 1, 2):
        poly = fmpq_poly([0])
        for l in range(kap // 2, J + 1):
            if c[l] == 0:
                continue
            n = 2 * l; p = l - kap // 2; N = n + 2
            coef = c[l] * fmpq(6, 2**(n - 1) * math.factorial(n + 2)) * ((-1)**p * math.comb(n, p))
            poly += coef * fmpq_poly([math.comb(N, i) * kap**(N - i) * (-1)**i for i in range(N + 1)])
        Q[kap] = poly
    P = {}; suf = fmpq_poly([0])
    for m in range(J - 1, -1, -1):
        suf = suf + Q[2 * m + 2]; P[m] = suf
    return P, c


def bern_nonneg(poly):
    cs = poly.coeffs()
    D = len(cs) - 1
    if D < 0:
        return True
    den = 1
    for cc in cs:
        den = den * cc.q // math.gcd(den, cc.q)
    Pc = [int(cc.p) * (den // int(cc.q)) for cc in cs]
    for k in range(D + 1):
        s = 0
        for i in range(k + 1):
            if Pc[i]:
                s += Pc[i] * math.comb(D - i, k - i)
        if s < 0:
            return False
    return True


def neg_points(P, lo, hi, depth, maxdepth, out, undecided):
    sub = P(fmpq_poly([lo, hi - lo]))
    if bern_nonneg(sub):
        return
    if P(lo) < 0:
        out.append(lo)
    if P(hi) < 0:
        out.append(hi)
    if depth >= maxdepth:
        undecided.append((lo + hi) / 2)
        return
    mid = (lo + hi) / 2
    if P(mid) < 0:
        out.append(mid)
    neg_points(P, lo, mid, depth + 1, maxdepth, out, undecided)
    neg_points(P, mid, hi, depth + 1, maxdepth, out, undecided)


def to_cert(prob, x, a, den_bits=200):
    J, D = prob.J, prob.D
    den = 2**den_bits
    q = []
    for xi in x:
        man, ex = xi.mid().man_exp()
        f = Fr(int(man)) * (Fr(2)**int(ex)) * den
        q.append(Fr(round(f), den))
    beta = q + [Fr(0), Fr(0)]
    mx = max(sum(beta[j] * math.comb(J, j) * math.comb(D - J, k - j) for j in range(max(0, k - (D - J)), min(J, k) + 1)) / math.comb(D, k) for k in range(D + 1))
    lam = Fr(1)
    if mx > 1:
        lam = Fr(math.floor(Fr(den) / mx), den)
        beta = [b * lam for b in beta]
    af = Fr(a)
    return dict(J=J, D=D, a='%d/%d' % (af.numerator, af.denominator),
                beta=['%d/%d' % (b.numerator, b.denominator) for b in beta]), float(lam)


def exact_L(cert):
    J = cert['J']; a = Fr(cert['a'])
    beta = [Fr(b) for b in cert['beta']]
    T = hp.bern_to_mono(J)
    c = [sum(beta[j] * T[l][j] for j in range(J + 1)) for l in range(J + 1)]
    A = -sum(c[l] * hp.M_exact(2 * l) for l in range(1, J + 1))
    C = sum(c[l] * math.comb(l, 2) for l in range(J + 1))
    return math.pi * float(a) * float(A) - 8 * math.pi**2 * float(a)**4 / 9 * float(C), c


def find_neg(cert, maxdepth=10):
    J = cert['J']
    beta_q = [fmpq(*map(int, b.split('/'))) for b in cert['beta']]
    P, c = pieces_from_beta(beta_q, J)
    pts, und = [], []
    for m in range(J):
        neg_points(P[m], fmpq(2 * m), fmpq(2 * m + 2), 0, maxdepth, pts, und)
    pts = sorted(set(Fr(int(p.p), int(p.q)) for p in pts))
    und = sorted(set(Fr(int(p.p), int(p.q)) for p in und))
    return pts, und


DENSE = bool(int(os.environ.get('DENSE_CUTS', '0')))


def cut_points(cert, pts, und, gap=Fr(1, 64)):
    """Cluster bad points; for each cluster add the exact minimiser of G on a 1/2048 grid around it."""
    J = cert['J']
    beta_q = [fmpq(*map(int, b.split('/'))) for b in cert['beta']]
    P, c = pieces_from_beta(beta_q, J)
    bad = sorted(set(pts) | set(und))
    clusters = []
    for p_ in bad:
        if clusters and p_ - clusters[-1][-1] <= gap:
            clusters[-1].append(p_)
        else:
            clusters.append([p_])
    out = []
    h = Fr(1, 2048)
    for cl in clusters:
        lo, hi = cl[0] - Fr(1, 128), cl[-1] + Fr(1, 128)
        k0, k1 = math.floor(lo / h), math.ceil(hi / h)
        best = None
        for k in range(max(k0, 1), min(k1, 2 * J * 2048 - 1) + 1):
            r = k * h
            m = min(int(r // 2), J - 1)
            v = P[m](fmpq(r.numerator, r.denominator))
            if best is None or v < best[0]:
                best = (v, r)
        out.append(best[1])
        if DENSE:                           # comb at 1/256 across the cluster
            k = 0
            while lo + k * Fr(1, 256) <= hi:
                out.append(lo + k * Fr(1, 256)); k += 1
        elif hi - lo > Fr(1, 16):            # wide cluster: also add a coarse comb
            k = 0
            while lo + k * Fr(1, 64) < hi:
                out.append(lo + k * Fr(1, 64)); k += 1
    return sorted(set(z for z in out if 0 < z < 2 * J))


def arb_log2(v):
    """Exponent e with |v| < 2^e (from the exact midpoint), -10^9 for 0."""
    man, ex = v.mid().man_exp()
    man = int(man)
    return abs(man).bit_length() + int(ex) if man else -10**9


def frac_log2(q):
    q = Fr(q)
    return (abs(q.numerator).bit_length() - q.denominator.bit_length() + 1) if q else -10**9


class LP:
    def __init__(self, J, D, prec, rs):
        self.prob = hp.Problem(J, D, prec)
        self.rs = []
        self.K = None
        self.add_rows(rs)

    def add_rows(self, rs):
        rs = [r for r in rs if r not in set(self.rs)]
        if not rs:
            return 0
        K, Hm = self.prob.K_rows(rs)
        n = self.prob.n
        ent = K.entries()
        rows = []
        for i in range(len(rs)):
            row = ent[i * n:(i + 1) * n]
            e = max(arb_log2(v) for v in row)          # exact exponent: no float underflow (J >= 50 tails)
            sc = arb(2)**(-e)
            rows.extend([(-v * sc).mid() for v in row])   # -G/norm <= -margin
        newK = arb_mat(len(rs), n, rows)
        self.rs = self.rs + list(rs)
        if self.K is None:
            self.K = newK
        else:
            self.K = arb_mat(self.K.nrows() + newK.nrows(), n, self.K.entries() + newK.entries())
        return len(rs)

    def solve(self, a, eps, tol=1e-40, verbose=True):
        prob = self.prob
        n = prob.n
        Erows = [hp.A_(v) for row in prob.E for v in row]
        A = arb_mat(self.K.nrows() + len(prob.E), n, self.K.entries() + Erows)
        b = [arb(-eps)] * self.K.nrows() + [arb(1)] * len(prob.E)
        c = prob.objective(a)
        x, y, s, info = hp.ipm(A, b, c, tol=tol, verbose=verbose)
        self.last = (y, s)
        return x, info


if __name__ == '__main__':
    J, D = int(sys.argv[1]), int(sys.argv[2]); a = Fr(sys.argv[3]); eps = float(sys.argv[4]); rpu = int(sys.argv[5])
    prec = int(sys.argv[6]); iters = int(sys.argv[7]); tag = sys.argv[8] if len(sys.argv) > 8 else ''
    t0 = time.time()
    rs = [Fr(i, rpu) for i in range(1, 2 * J * rpu)]
    lp = LP(J, D, prec, rs)
    print('built rows', len(lp.rs), round(time.time() - t0, 1), flush=True)
    best = None
    for it in range(iters):
        x, info = lp.solve(a, eps)
        cert, lam = to_cert(lp.prob, x, a)
        Lf, c = exact_L(cert)
        pts, und = find_neg(cert)
        out = 'cert_J%d_D%d_%s.json' % (J, D, tag or 'x')
        json.dump(cert, open(out, 'w'))
        print(json.dumps(dict(it=it, ipm_obj=float(info['pobj']), ipm_it=info['it'], L=Lf, lam=lam, nneg=len(pts), nund=len(und),
                              first=[str(z) for z in pts[:4]], und=[str(z) for z in und[:4]], cJ=float(c[J]), secs=round(time.time() - t0, 1))), flush=True)
        if not pts and not und:
            print('CANDIDATE', out, flush=True)
            break
        newpts = cut_points(cert, pts, und)
        nadd = lp.add_rows(newpts)
        print('  added', nadd, [str(z) for z in newpts[:6]], flush=True)
        if nadd == 0:
            print('STUCK', flush=True)
            break


_HP = {}


def H_piece(l, m):
    """Exact fmpq_poly of H_{2l}(r) on piece [2m, 2m+2] (zero if l <= m)."""
    key = (l, m)
    if key not in _HP:
        n = 2 * l; N = n + 2
        poly = fmpq_poly([0])
        for p in range(0, l - m):
            kap = n - 2 * p
            poly += ((-1)**p * math.comb(n, p)) * fmpq_poly([math.comb(N, i) * kap**(N - i) * (-1)**i for i in range(N + 1)])
        _HP[key] = poly * fmpq(6, 2**(n - 1) * math.factorial(n + 2))
    return _HP[key]


_PB = {}


def piece_basis(J, m):
    """[P_{m,j}] j = 0..J-2: G on piece m = sum_j beta_j P_{m,j}."""
    key = (J, m)
    if key not in _PB:
        T = hp.bern_to_mono(J)
        out = []
        for j in range(J - 1):
            poly = fmpq_poly([0])
            for l in range(max(j, m + 1, 1), J + 1):
                if T[l][j]:
                    poly += T[l][j] * H_piece(l, m)
            out.append(poly)
        _PB[key] = out
    return _PB[key]


def bern_coeffs(poly, lo, hi, N):
    """Degree-N Bernstein coefficients (Fractions) of poly on [lo, hi] (poly degree <= N)."""
    sub = poly(fmpq_poly([lo, hi - lo]))
    cs = sub.coeffs() + [fmpq(0)] * (N + 1 - len(sub.coeffs()))
    a = [Fr(int(c.p), int(c.q)) for c in cs]
    return [sum(a[i] * Fr(math.comb(k, i), math.comb(N, i)) for i in range(k + 1)) for k in range(N + 1)]


def bern_rows(J, lo, hi):
    """Rows (list of lists of Fractions, length J-1): Bernstein coefficients of G on [lo,hi] as linear forms in beta."""
    m = int(Fr(lo) // 2)
    assert Fr(hi) <= 2 * m + 2
    N = 2 * J + 2
    cols = [bern_coeffs(P, fmpq(lo.numerator, lo.denominator), fmpq(hi.numerator, hi.denominator), N) for P in piece_basis(J, m)]
    return [[cols[j][k] for j in range(J - 1)] for k in range(N + 1)]
