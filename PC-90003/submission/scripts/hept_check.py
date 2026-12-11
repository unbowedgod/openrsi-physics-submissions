"""Independent minimal checker for the heptagon inequalities (M) and (O) of Marshall v1.0.1.

Written from the definitions in PROOFS-DRAFT.md sections 0-1, not from bnb2.py:
  * rigorous part: mpmath.iv interval arithmetic (113-bit) plus exact rationals for the D5 table;
    edge directions enter through complex numbers (dx + i dy)/r, so no arctangent is used;
  * float part (numpy) only to search for candidate points; every reported verdict is the
    interval one.
Data files (f coefficients, D5 nodes and bins) are passed in by path and read with
allow_pickle=False / json.
"""
import json, math
from fractions import Fraction as Fr
import numpy as np
from mpmath import iv, mpf
from mpmath.libmp import to_rational


def lo_fr(v):
    """exact lower endpoint of an mpmath interval as a Fraction"""
    return Fr(*to_rational(v._mpi_[0]))


def hi_fr(v):
    """exact upper endpoint of an mpmath interval as a Fraction"""
    return Fr(*to_rational(v._mpi_[1]))

iv.prec = 113
PI = iv.pi
U = iv.cos(PI / 7)                                   # u = cos(pi/7)
AREA_H = iv.mpf(7) / 2 * iv.sin(2 * PI / 7)          # area of the unit-circumradius heptagon
DDL = 2 * (-111 + 492 * U - 356 * U ** 2) / 97       # double-lattice density
ACRIT = AREA_H / (2 * DDL)
TAU = iv.mpf(1.5326754446782214)                     # the binary64 sweep target (exact)
MU = iv.mpf([-1.1684855e-12, -1.1684853e-12])        # HEPT_MU interval used by all runs


class Data:
    def __init__(self, fpath, d5nodes, d5bins):
        c = np.load(fpath, allow_pickle=False).astype(float).reshape(4, 5, 5)
        self.cf = c.copy()                                     # float copy for the search
        self.cf[0, 1, 4] += -1.1684854e-12
        self.c = [[[iv.mpf(float(c[k, a, b])) for b in range(5)] for a in range(5)] for k in range(4)]
        self.c[0][1][4] = self.c[0][1][4] + MU                 # flat index 9 = (0, 1, 4)
        D = np.load(d5nodes, allow_pickle=False)
        bins = json.load(open(d5bins))
        self.rb = [Fr(float(v)) for v in bins['rb']]; self.cb = [Fr(float(v)) for v in bins['cb']]
        self.Dn = [[Fr(float(v)) for v in row] for row in D]
        self.rbf = np.array(bins['rb'], float); self.cbf = np.array(bins['cb'], float); self.Df = D.astype(float)

    # ---------------- rigorous (interval) ----------------
    def g_iv(self, r, Ea, Eb):
        """g(r, a, b) with Ea = e^{7ia}, Eb = e^{7ib} given as (re, im) interval pairs."""
        x = (2 * r - 2 * U - 4) / (4 - 2 * U)
        T = [iv.mpf(1), x, 2 * x * x - 1, 4 * x ** 3 - 3 * x]
        def feats(E):
            c1, s1 = E; c2 = c1 * c1 - s1 * s1; s2 = 2 * c1 * s1
            return [iv.mpf(1), c1, s1, c2, s2]
        Fa, Fb = feats(Ea), feats(Eb)
        tot = iv.mpf(0)
        for k in range(4):
            sk = iv.mpf(0)
            for a in range(5):
                inner = iv.mpf(0)
                for b in range(5):
                    inner += self.c[k][a][b] * Fb[b]
                sk += Fa[a] * inner
            tot += T[k] * sk
        return tot

    def f_iv(self, dx, dy, ti, tj):
        """f of the ccw edge i -> j with displacement (dx, dy) and orientations ti, tj."""
        r = iv.sqrt(dx * dx + dy * dy)
        wr, wi = dx / r, dy / r                       # e^{i phi}
        # conj(w)^7
        pr, pi_ = iv.mpf(1), iv.mpf(0)
        for _ in range(7):
            pr, pi_ = pr * wr + pi_ * wi, pi_ * wr - pr * wi
        def E(t):
            c, s = iv.cos(7 * t), iv.sin(7 * t)
            return (c * pr - s * pi_, c * pi_ + s * pr)       # e^{7it} * conj(w)^7 = e^{7i(t - phi)}
        Ea, Eb = E(ti), E(tj)
        neg = lambda z: (-z[0], -z[1]); cj = lambda z: (z[0], -z[1])
        # f = g(a,b) - g(b+pi/7, a+pi/7) + g(pi/7-b, pi/7-a) - g(-a,-b);  e^{7i(s+pi/7)} = -e^{7is}
        return (self.g_iv(r, Ea, Eb) - self.g_iv(r, neg(Eb), neg(Ea))
                + self.g_iv(r, neg(cj(Eb)), neg(cj(Ea))) - self.g_iv(r, cj(Ea), cj(Eb)))

    def b_iv(self, P):
        d, x, y, t0, t1, t2 = [iv.mpf(float(v)) for v in P]
        area = d * y / 2
        return (area + self.f_iv(d, iv.mpf(0), t0, t1) + self.f_iv(x - d, y, t1, t2)
                + self.f_iv(-x, -y, t2, t0))

    @staticmethod
    def separated_iv(P):
        """True if every pair is certified interior-disjoint (some edge normal with gap >= 0)."""
        d, x, y, t0, t1, t2 = [iv.mpf(float(v)) for v in P]
        C = [(iv.mpf(0), iv.mpf(0)), (d, iv.mpf(0)), (x, y)]; T = [t0, t1, t2]
        V = [[(C[q][0] + iv.cos(T[q] + 2 * PI * m / 7), C[q][1] + iv.sin(T[q] + 2 * PI * m / 7)) for m in range(7)] for q in range(3)]
        for i, j in ((0, 1), (1, 2), (0, 2)):
            ok = False
            for own, oth in ((i, j), (j, i)):
                for k in range(7):
                    a = T[own] + PI * (2 * k + 1) / 7
                    nx, ny = iv.cos(a), iv.sin(a)
                    lo_oth = min(lo_fr(nx * px + ny * py) for px, py in V[oth])
                    hi_own = max(hi_fr(nx * px + ny * py) for px, py in V[own])
                    if lo_oth >= hi_own: ok = True; break
                if ok: break
            if not ok: return False
        return True

    @staticmethod
    def geom_iv(P):
        d, x, y = [iv.mpf(float(v)) for v in P[:3]]
        r02 = x * x + y * y; r12 = (x - d) ** 2 + y * y
        circ_ok = hi_fr(r02 * r12) <= lo_fr(16 * y * y)            # circumradius <= 2
        dot2 = -x * (d - x) + y * y                         # >= 0 iff angle at c2 nonobtuse
        return dict(circ_ok=bool(circ_ok), nonobtuse=lo_fr(dot2) >= 0, obtuse=hi_fr(dot2) < 0,
                    longest01=hi_fr(r02) <= lo_fr(d * d) and hi_fr(r12) <= lo_fr(d * d), r02=r02, r12=r12, dot2=dot2)

    # D5: exact bilinear interpolant on rational nodes; bounds over a rectangle by corners
    def _d5_rect(self, rlo, rhi, clo, chi, want_max):
        rb, cb, Dn = self.rb, self.cb, self.Dn
        rlo = max(rlo, rb[0]); rhi = min(rhi, rb[-1]); clo = max(clo, cb[0]); chi = min(chi, cb[-1])
        if rlo > rhi or clo > chi: return None
        best = None
        for i in range(len(rb) - 1):
            if rhi < rb[i] or rlo > rb[i + 1]: continue
            for j in range(len(cb) - 1):
                if chi < cb[j] or clo > cb[j + 1]: continue
                for rr in (max(rlo, rb[i]), min(rhi, rb[i + 1])):
                    for cc in (max(clo, cb[j]), min(chi, cb[j + 1])):
                        t = (rr - rb[i]) / (rb[i + 1] - rb[i]); s = (cc - cb[j]) / (cb[j + 1] - cb[j])
                        v = ((1 - t) * (1 - s) * Dn[i][j] + t * (1 - s) * Dn[i + 1][j]
                             + (1 - t) * s * Dn[i][j + 1] + t * s * Dn[i + 1][j + 1])
                        best = v if best is None else (max(best, v) if want_max else min(best, v))
        return best

    def dhat_ub(self, r, c):
        """upper bound of Dhat(r, c) = max_{c' in [-c, 0]} D5(r, c') (0 if c <= 0 or r < rb0)."""
        if hi_fr(c) <= 0 or hi_fr(r) < self.rb[0]: return Fr(0)
        v = self._d5_rect(lo_fr(r), hi_fr(r), -hi_fr(c), Fr(0), True)
        return max(v, Fr(0)) if v is not None else Fr(0)

    def dout_lb(self, r, cg):
        """lower bound of D5(r, cos gamma) for an obtuse angle (cg < 0)."""
        if hi_fr(r) < self.rb[0]: return Fr(0)
        v = self._d5_rect(lo_fr(r), hi_fr(r), lo_fr(cg), min(hi_fr(cg), Fr(0)), False)
        return max(v, Fr(0)) if v is not None else Fr(0)

    def obt_lhs_iv(self, P):
        """rigorous lower bound of b + Dout - Chat (statement (O))."""
        d, x, y = [iv.mpf(float(v)) for v in P[:3]]
        G = self.geom_iv(P); r02, r12 = G['r02'], G['r12']
        r20, r12s = iv.sqrt(r02), iv.sqrt(r12)
        cg = G['dot2'] / (r20 * r12s)                                  # cos at c2 (opposite 01)
        ca12 = x / r20                                                  # cos at c0, opposite edge 12
        ca20 = (d - x) / r12s                                           # cos at c1, opposite edge 20
        b = self.b_iv(P)
        chat = self.dhat_ub(r12s, ca12) + self.dhat_ub(r20, ca20)
        if G['obtuse']:
            dout = self.dout_lb(d, cg)
        elif G['nonobtuse']:
            dout = Fr(0); chat += self.dhat_ub(d, cg)
        else:
            return None
        self.last_parts = (dout, chat)                                 # exact rational bounds
        return b + iv.mpf(dout.numerator) / dout.denominator - iv.mpf(chat.numerator) / chat.denominator

    # ---------------- float (search only) ----------------
    def b_float(self, P):
        P = np.atleast_2d(P); d, x, y, t0, t1, t2 = P.T
        u = math.cos(math.pi / 7)
        def g(r, a, b):
            X = (2 * r - 2 * u - 4) / (4 - 2 * u)
            T = np.stack([np.ones_like(X), X, 2 * X * X - 1, 4 * X ** 3 - 3 * X])
            Fa = np.stack([np.ones_like(a), np.cos(7 * a), np.sin(7 * a), np.cos(14 * a), np.sin(14 * a)])
            Fb = np.stack([np.ones_like(b), np.cos(7 * b), np.sin(7 * b), np.cos(14 * b), np.sin(14 * b)])
            return np.einsum('kab,kn,an,bn->n', self.cf, T, Fa, Fb)
        p7 = math.pi / 7
        def f(r, a, b): return g(r, a, b) - g(r, b + p7, a + p7) + g(r, p7 - b, p7 - a) - g(r, -a, -b)
        r12 = np.hypot(x - d, y); ph12 = np.arctan2(y, x - d)
        r20 = np.hypot(x, y); ph20 = np.arctan2(-y, -x)
        return d * y / 2 + f(d, t0, t1) + f(r12, t1 - ph12, t2 - ph12) + f(r20, t2 - ph20, t0 - ph20)

    def d5_float(self, r, c):
        r = np.asarray(r, float); c = np.asarray(c, float)
        out = np.zeros(r.shape)
        m = r >= self.rbf[0]
        i = np.clip(np.searchsorted(self.rbf, r, 'right') - 1, 0, len(self.rbf) - 2)
        j = np.clip(np.searchsorted(self.cbf, c, 'right') - 1, 0, len(self.cbf) - 2)
        t = np.clip((r - self.rbf[i]) / (self.rbf[i + 1] - self.rbf[i]), 0, 1)
        s = np.clip((c - self.cbf[j]) / (self.cbf[j + 1] - self.cbf[j]), 0, 1)
        D = self.Df
        v = (1 - t) * (1 - s) * D[i, j] + t * (1 - s) * D[i + 1, j] + (1 - t) * s * D[i, j + 1] + t * s * D[i + 1, j + 1]
        return np.where(m & (c <= 0) & (c >= -1), v, 0.0)

    def dhat_float(self, r, c):
        """max of D5(r, c') over c' in [-c, 0]; for fixed r, D5 is linear in c' on each c-cell, so the max is
        attained at a grid node inside the interval or at the endpoint -c (float, search only)."""
        r = np.asarray(r, float); c = np.asarray(c, float); cp = np.maximum(c, 0)
        cand = np.concatenate([-cp[:, None], np.broadcast_to(self.cbf, (len(r), len(self.cbf)))], 1)   # (n, 22)
        ok = cand >= -cp[:, None]
        vals = self.d5_float(np.repeat(r[:, None], cand.shape[1], 1).ravel(), cand.ravel()).reshape(cand.shape)
        best = np.where(ok, vals, 0.0).max(1)
        return np.where(c > 0, best, 0.0)

    def obt_float(self, P):
        P = np.atleast_2d(P); d, x, y = P[:, 0], P[:, 1], P[:, 2]
        r20 = np.hypot(x, y); r12 = np.hypot(x - d, y)
        cg = (-x * (d - x) + y * y) / (r20 * r12); ca12 = x / r20; ca20 = (d - x) / r12
        b = self.b_float(P)
        chat = self.dhat_float(r12, ca12) + self.dhat_float(r20, ca20)
        obt = cg < 0
        dout = np.where(obt, self.d5_float(d, cg), 0.0)
        chat = chat + np.where(obt, 0.0, self.dhat_float(d, cg))
        return b + dout - chat


def gaps_float(P):
    """per pair, the max over the 14 edge normals of the separation gap (>= 0 means disjoint interiors)."""
    P = np.atleast_2d(P); n = len(P)
    d, x, y, t0, t1, t2 = P.T
    C = [(np.zeros(n), np.zeros(n)), (d, np.zeros(n)), (x, y)]; T = [t0, t1, t2]
    m = np.arange(7)
    V = [(C[q][0][:, None] + np.cos(T[q][:, None] + 2 * np.pi * m / 7), C[q][1][:, None] + np.sin(T[q][:, None] + 2 * np.pi * m / 7)) for q in range(3)]
    out = []
    for i, j in ((0, 1), (1, 2), (0, 2)):
        best = np.full(n, -np.inf)
        for own, oth in ((i, j), (j, i)):
            a = T[own][:, None] + np.pi * (2 * m + 1) / 7                       # (n,7) normals
            nx, ny = np.cos(a), np.sin(a)
            po = nx[:, :, None] * V[own][0][:, None, :] + ny[:, :, None] * V[own][1][:, None, :]
            pt = nx[:, :, None] * V[oth][0][:, None, :] + ny[:, :, None] * V[oth][1][:, None, :]
            gap = pt.min(2) - po.max(2)
            best = np.maximum(best, gap.max(1))
        out.append(best)
    return np.stack(out, 1)


def admissible_float(P, mode):
    P = np.atleast_2d(P); d, x, y = P[:, 0], P[:, 1], P[:, 2]
    r02 = x * x + y * y; r12 = (x - d) ** 2 + y * y
    ok = (r02 <= d * d) & (r12 <= d * d) & (x <= d / 2) & (x >= 0) & (y > 0)
    ok &= r02 * r12 <= 16 * y * y
    if mode == 'main': ok &= (-x * (d - x) + y * y) >= 0
    else: ok &= d >= 2.548
    ok &= gaps_float(P).min(1) >= 0
    return ok
