"""High-precision LP for the PC-1325 sinc^2-polynomial family (tracker #327), free Bernstein basis.

Variables: beta_0..beta_{J-2} (Bernstein coefficients of F, degree J); beta_{J-1} = beta_J = 0 (F(1)=F'(1)=0).
Constraints: degree-D Bernstein coefficients of F <= 1 (Fourier side, exact certificate condition);
             G(r_i) = sum_l c_l H_{2l}(r_i) >= margin_i at sample points r_i in (0, 2J) (real space).
Objective:   L = pi a A - (8 pi^2 a^4 / 9) C,  A = -sum c_l M_{2l},  C = sum binom(l,2) c_l.
LP solved by a Mehrotra predictor-corrector interior-point method in python-flint arb_mat arithmetic
(midpoints only; precision set by the caller), so there is no double-precision cancellation anywhere.
"""
import math, time, json
from fractions import Fraction as Fr
import flint
from flint import arb, arb_mat, fmpq, fmpq_poly


def M_exact(n):
    s = sum((-1)**p * math.comb(n, p) * Fr(n - 2 * p)**(n + 1) for p in range(n // 2))
    return Fr(2, 2**(n - 1) * math.factorial(n + 1)) * s


def bern_to_mono(J):
    T = [[0] * (J + 1) for _ in range(J + 1)]
    for j in range(J + 1):
        for l in range(j, J + 1):
            T[l][j] = math.comb(J, j) * math.comb(J - j, l - j) * (-1)**(l - j)
    return T


def A_(q):
    q = Fr(q)
    return arb(q.numerator) / q.denominator


class Problem:
    def __init__(self, J, D, prec):
        self.J, self.D, self.prec = J, D, prec
        flint.ctx.prec = prec
        n = J - 1
        self.n = n
        T = bern_to_mono(J)
        self.T = T
        # H index l = 1..J -> column map onto beta_0..beta_{J-2}
        self.Tsub = arb_mat(J, n, [arb(T[l][j]) for l in range(1, J + 1) for j in range(n)])
        Ms = [Fr(0)] + [M_exact(2 * l) for l in range(1, J + 1)]
        self.Avec = [-sum(T[l][j] * Ms[l] for l in range(J + 1)) for j in range(n)]
        self.Cvec = [sum(T[l][j] * math.comb(l, 2) for l in range(J + 1)) for j in range(n)]
        E = []
        for k in range(D + 1):
            row = [Fr(0)] * n
            for j in range(max(0, k - (D - J)), min(J, k) + 1):
                if j < n:
                    row[j] = Fr(math.comb(J, j) * math.comb(D - J, k - j), math.comb(D, k))
            E.append(row)
        self.E = E
        self.kl = [None] + [arb(6) / (arb(2)**(2 * l - 1) * arb.fac_ui(2 * l + 2)) for l in range(1, J + 1)]

    def H_row(self, r):
        """[H_2(r), ..., H_{2J}(r)] in arb at rational r."""
        J = self.J
        ra = A_(r)
        out = []
        for l in range(1, J + 1):
            n = 2 * l
            s = arb(0)
            for p in range(l):
                t = n - 2 * p - r
                if t > 0:
                    s += (-1)**p * math.comb(n, p) * (n - 2 * p - ra)**(n + 2)
            out.append(s * self.kl[l])
        return out

    def K_rows(self, rs):
        """arb_mat (len(rs) x n): G(r_i) = K[i,:] . beta."""
        Hm = arb_mat(len(rs), self.J, [h for r in rs for h in self.H_row(r)])
        return Hm * self.Tsub, Hm

    def objective(self, a):
        a = A_(a)
        pi = arb.pi()
        return [pi * a * A_(Av) - 8 * pi**2 * a**4 / 9 * A_(Cv) for Av, Cv in zip(self.Avec, self.Cvec)]


def ipm(A, b, c, tol=1e-40, maxit=None, verbose=True, frac=0.99):
    """maximize c.x s.t. A x <= b (x free). A: arb_mat m x n, b, c: lists of arb. Returns (x, y, info)."""
    maxit = maxit or int(__import__('os').environ.get('IPM_MAXIT', '400'))
    m, n = A.nrows(), A.ncols()
    A = A.mid()
    At = A.transpose()
    Aent = A.entries()
    x = [arb(0)] * n
    s = [max(bi, arb(0)) + 1 for bi in b]
    y = [arb(1)] * m
    cm = arb_mat(n, 1, c)
    bnorm = max(abs(float(bi)) for bi in b) + 1
    cnorm = max(abs(float(ci)) for ci in c) + 1
    t0 = time.time()
    info = {}
    for it in range(maxit):
        xm = arb_mat(n, 1, x)
        Ax = (A * xm).entries()
        rp = [bi - ai - si for bi, ai, si in zip(b, Ax, s)]
        Aty = (At * arb_mat(m, 1, y)).entries()
        rd = [ci - ai for ci, ai in zip(c, Aty)]
        mu = sum(si * yi for si, yi in zip(s, y)) / m
        pobj = sum(ci * xi for ci, xi in zip(c, x))
        dobj = sum(bi * yi for bi, yi in zip(b, y))
        rpn = max(abs(float(v)) for v in rp) / bnorm
        rdn = max(abs(float(v)) for v in rd) / cnorm
        gap = abs(float(pobj - dobj)) / (1 + abs(float(pobj)))
        if verbose:
            if it % int(__import__('os').environ.get('IPMV', '10')) == 0: print('  it %3d pobj %.15f gap %.2e mu %.2e rp %.1e rd %.1e  %.0fs' % (it, float(pobj), gap, float(mu), rpn, rdn, time.time() - t0), flush=True)
        if gap < tol and rpn < tol and rdn < tol:
            break
        d = [yi / si for yi, si in zip(y, s)]
        # N = A^T diag(d) A
        Ad = arb_mat(m, n, [Aent[i * n + j] * d[i] for i in range(m) for j in range(n)])
        N = (At * Ad).mid()

        def solve_dir(w):
            # w: vector (sigma mu - corr), returns dx, ds, dy
            v = [di * rpi - wi / si + yi for di, rpi, wi, si, yi in zip(d, rp, w, s, y)]
            rhs = arb_mat(n, 1, [rdi + ti for rdi, ti in zip(rd, (At * arb_mat(m, 1, v)).entries())])
            dx = N.solve(rhs, algorithm='approx').entries()
            Adx = (A * arb_mat(n, 1, dx)).entries()
            ds = [rpi - ai for rpi, ai in zip(rp, Adx)]
            dy = [wi / si - yi - di * dsi for wi, si, yi, di, dsi in zip(w, s, y, d, ds)]
            return dx, ds, dy

        def maxstep(v, dv):
            a = 1.0
            for vi, dvi in zip(v, dv):
                if dvi < 0:
                    a = min(a, float(-vi / dvi))
            return a

        zero = [arb(0)] * m
        dxa, dsa, dya = solve_dir(zero)
        ap = min(1.0, maxstep(s, dsa)); ad = min(1.0, maxstep(y, dya))
        apa, ada = arb(ap), arb(ad)
        mua = sum((si + apa * dsi) * (yi + ada * dyi) for si, dsi, yi, dyi in zip(s, dsa, y, dya)) / m
        sigma = (mua / mu)**3
        smu = sigma * mu
        w = [smu - dsi * dyi for dsi, dyi in zip(dsa, dya)]
        dx, ds, dy = solve_dir(w)
        ap = min(1.0, frac * maxstep(s, ds)); ad = min(1.0, frac * maxstep(y, dy))
        apa, ada = arb(ap), arb(ad)
        x = [(xi + apa * dxi).mid() for xi, dxi in zip(x, dx)]
        s = [(si + apa * dsi).mid() for si, dsi in zip(s, ds)]
        y = [(yi + ada * dyi).mid() for yi, dyi in zip(y, dy)]
    info['converged'] = bool(gap < tol and rpn < tol and rdn < tol)
    info.update(it=it, pobj=pobj, dobj=dobj, gap=gap, rp=rpn, rd=rdn, mu=float(mu), secs=time.time() - t0)
    return x, y, s, info
