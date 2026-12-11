"""Rigorous (Arb ball arithmetic) jet-Taylor integrator for the planar equal-mass 3-body problem.

Computes enclosures of the 3-jet of the full-period Poincare map of the reduced (zero angular momentum)
system on the section q3 = 0 (syzygy), dq3/dt > 0, in the canonical section coordinates (q1, q2, p1, p2).

Reduced coordinates (as in Kapela-Simo 2011/2017 and the P33 setup review):
  x = r_b - r_a, y = r_c - r_a, q1 = |x|, e1 = x/|x|, e2 = rot90(e1), q2 = y.e1, q3 = y.e2,
  P_x = v_b, P_y = v_c (unit masses, CM at rest), p1 = P_x.e1, p2 = P_y.e1, p3 = P_y.e2.
  H = |P_x|^2 + |P_y|^2 + P_x.P_y - 1/|x| - 1/|y| - 1/|y-x|, J = 0 => P_x.e2 = -(q2 p3 - q3 p2)/q1.
Labels vs Hristov et al. 2025 (bodies 1,2,3 at (-1,0),(0,0),(1,0)): a = 3, b = 1, c = 2.

Rigour: every quantity is an Arb ball. One step from t_s:
  * Taylor coefficients c_0..c_p of the jet-lifted ODE by second-order Picard iteration on arb_series
    (exact enclosures for all initial data in the input balls);
  * complex a-priori enclosure Z with Y0 + D(0,R) F(Z) inside Z (componentwise acb), so the solution
    is analytic on |tau| <= R with values in Z; Cauchy: |c_k| <= sup|Z - Y0| / R^k;
  * value at h = qR: sum_{k<=p} c_k h^k + ball(sup|Z-Y0| q^(p+1)/(1-q)).
"""
import itertools, math, sys, time
from flint import arb, acb, arb_series, arb_poly, ctx


def setprec(bits, order):
    ctx.prec = bits
    ctx.cap = order + 1


# ---------------------------------------------------------------- jets
class JetSpace:
    """Truncated polynomials of total degree <= N in d variables; coefficients of any ring-like type."""

    def __init__(self, d, N):
        self.d, self.N = d, N
        mons = []
        for deg in range(N + 1):
            for m in itertools.product(range(deg + 1), repeat=d):
                if sum(m) == deg:
                    mons.append(m)
        self.mons, self.M = mons, len(mons)
        self.idx = {m: i for i, m in enumerate(mons)}
        self.deg = [sum(m) for m in mons]
        self.prods = [[] for _ in mons]
        for i, a in enumerate(mons):
            for j, b in enumerate(mons):
                if self.deg[i] + self.deg[j] <= N:
                    self.prods[self.idx[tuple(x + y for x, y in zip(a, b))]].append((i, j))

    def mul(self, A, B):
        out = []
        for lst in self.prods:
            i, j = lst[0]
            s = A[i] * B[j]
            for i, j in lst[1:]:
                s = s + A[i] * B[j]
            out.append(s)
        return out

    def add(self, A, B):
        return [a + b for a, b in zip(A, B)]

    def sub(self, A, B):
        return [a - b for a, b in zip(A, B)]

    def scale(self, A, c):
        return [a * c for a in A]

    def lin(self, terms):
        """sum c_i A_i for small integer/arb c_i."""
        out = None
        for c, A in terms:
            T = A if c == 1 else ([-a for a in A] if c == -1 else [a * c for a in A])
            out = T if out is None else [x + y for x, y in zip(out, T)]
        return out

    def series_fn(self, A, coeffs, f0, inv0):
        """f(A) for f with f(a0 + n) = f0 * sum_m coeffs[m] (n/a0)^m (truncated at N)."""
        N = self.N
        zero = A[0] * 0
        u = [zero] + [a * inv0 for a in A[1:]]
        S = [zero + coeffs[N]] + [zero] * (self.M - 1)
        for m in range(N - 1, -1, -1):
            S = self.mul(u, S)
            S[0] = S[0] + coeffs[m]
        return [s * f0 for s in S]


BIN_M32 = [arb(1), arb(-3) / 2, arb(15) / 8, arb(-35) / 16, arb(315) / 128]   # (1+u)^(-3/2)
BIN_P12 = [arb(1), arb(1) / 2, arb(-1) / 8, arb(1) / 16, arb(-5) / 128]       # (1+u)^(1/2)
BIN_M1 = [arb(1), arb(-1), arb(1), arb(-1), arb(1)]                          # (1+u)^(-1)


def jpow_m32(js, A):
    a0 = A[0]
    r = a0.rsqrt()
    inv0 = r * r
    return js.series_fn(A, BIN_M32, inv0 * r, inv0)


def jsqrt(js, A):
    a0 = A[0]
    return js.series_fn(A, BIN_P12, a0.sqrt(), 1 / a0)


def jinv(js, A):
    a0 = A[0]
    i0 = 1 / a0
    return js.series_fn(A, BIN_M1, i0, i0)


# ---------------------------------------------------------------- vector field
def accel(js, R, powfn):
    """R = [x1, x2, y1, y2] jets with x = r_b - r_a, y = r_c - r_a. Returns [xdd1, xdd2, ydd1, ydd2]."""
    x1, x2, y1, y2 = R
    pairs = ((x1, x2), (y1, y2), (js.sub(y1, x1), js.sub(y2, x2)))   # ab, ac, bc
    f = []
    for dx, dy in pairs:
        s = js.add(js.mul(dx, dx), js.mul(dy, dy))
        g = powfn(js, s)
        f.append((js.mul(dx, g), js.mul(dy, g)))
    fab, fac, fbc = f
    L = js.lin
    xdd = [L([(-2, fab[i]), (1, fbc[i]), (-1, fac[i])]) for i in range(2)]
    ydd = [L([(-2, fac[i]), (-1, fbc[i]), (-1, fab[i])]) for i in range(2)]
    return [xdd[0], xdd[1], ydd[0], ydd[1]]


def min_dist2_lower(js, R):
    """Squared pair distances (constant jet component), for reporting."""
    x1, x2, y1, y2 = [J[0] for J in R]
    return [x1 * x1 + x2 * x2, y1 * y1 + y2 * y2, (y1 - x1) ** 2 + (y2 - x2) ** 2]


# ---------------------------------------------------------------- one Taylor step
def picard_series(js, R0, V0, p):
    """Taylor coefficients 0..p of the jet-lifted solution (second-order Picard, growing truncation)."""
    L = p + 1
    M = js.M
    Rs = [[arb_series([R0[i][k], V0[i][k]], prec=L) for k in range(M)] for i in range(4)]
    R0s = [[arb_series([R0[i][k]], prec=L) for k in range(M)] for i in range(4)]
    V0s = [[arb_series([V0[i][k]], prec=L) for k in range(M)] for i in range(4)]
    Vs = V0s
    nit = (p - 2 + 1) // 2 + 1
    for j in range(nit + 1):
        Lj = min(L, 4 + 2 * j)
        Rs = [[arb_series(s.coeffs(), prec=Lj) for s in J] for J in Rs]
        A = accel(js, Rs, jpow_m32)
        Vs = [[V0s[i][k] + A[i][k].integral() for k in range(M)] for i in range(4)]
        Rs = [[R0s[i][k] + Vs[i][k].integral() for k in range(M)] for i in range(4)]
    return Rs, Vs


def acb_ball(mid, rad):
    return acb(arb(0, rad), arb(0, rad)) if mid is None else mid


def apriori(js, Y0, Rd, iters=25):
    """Y0: list of 8 jets (arb). Find complex box Z with Y0 + D(0,Rd) F(Z) in int(Z). Returns Z or None."""
    D = acb(arb(0, Rd), arb(0, Rd))
    Y0c = [[acb(c) for c in J] for J in Y0]
    Z = [list(J) for J in Y0c]
    tiny = arb(2) ** (-ctx.prec + 20)
    for it in range(iters):
        try:
            A = accel(js, Z[0:4], jpow_m32)
        except Exception:
            return None
        F = Z[4:8] + A
        W = [[Y0c[i][k] + D * F[i][k] for k in range(js.M)] for i in range(8)]
        ok = True
        for i in range(8):
            for k in range(js.M):
                w = W[i][k]
                if not (w.real.is_finite() and w.imag.is_finite()):
                    return None
                if ok and not Z[i][k].contains_interior(w):
                    ok = False
        if ok and it > 0:
            # check pair distances squared have positive real part on Z (principal branch analytic)
            for dx2 in _pair_s(js, Z):
                if not (dx2.real > 0):
                    return None
            return Z
        Z = [[_inflate(W[i][k], tiny) for k in range(js.M)] for i in range(8)]
    return None


def _pair_s(js, Z):
    return min_dist2_lower(js, Z[0:4])


INFL = 1.25


def _inflate(w, tiny):
    re, im = w.real, w.imag
    return acb(arb(re.mid(), re.rad() * INFL + tiny), arb(im.mid(), im.rad() * INFL + tiny))


def horner(coeffs, t):
    s = coeffs[-1]
    for c in reversed(coeffs[:-1]):
        s = s * t + c
    return s


def ball0(r):
    return arb(0, r)


class Step:
    """One validated Taylor step: series (per component, per jet monomial), Cauchy data, chosen h."""

    def __init__(self, js, Y0, p, q, Rd):
        self.js, self.p, self.q = js, p, q
        self.Y0 = Y0
        Rs, Vs = picard_series(js, Y0[0:4], Y0[4:8], p)
        self.S = Rs + Vs
        self.C = [[s.coeffs() for s in J] for J in self.S]
        for J in self.C:
            for k in range(len(J)):
                while len(J[k]) < p + 1:
                    J[k].append(arb(0))
        Z = None
        while Z is None:
            Z = apriori(js, Y0, Rd)
            if Z is None:
                Rd = Rd / 2
                if Rd < 1e-12:
                    raise RuntimeError('apriori failed')
        self.Rd = Rd
        self.Z = Z
        # M[i][k] = sup |Z - Y0|
        self.Mc = [[(Z[i][k] - acb(Y0[i][k])).abs_upper() for k in range(js.M)] for i in range(8)]
        self.h = arb(float(arb(q) * Rd))  # exact dyadic step

    def tail(self, i, k, tau_abs, deriv=0):
        """Bound on |d^m/dtau^m sum_{k>p} c_k tau^k| for |tau| <= tau_abs (< Rd), m = deriv <= 3."""
        Mv = self.Mc[i][k]
        r = arb(tau_abs) / self.Rd
        p = self.p
        # sum_{k>p} k^m M R^{-m} r^(k-m) <= M R^{-m} (p+1)^m r^(p+1-m) / (1-r)^(m+1) * (m+1)! (crude)
        fac = [1, 1, 2, 6, 24][deriv]
        return Mv / self.Rd ** deriv * arb(p + 1 + deriv) ** deriv * r ** (p + 1 - deriv) / (1 - r) ** (deriv + 1) * fac

    def value(self, t):
        """State jets at tau = t (0 <= t <= h), with tail."""
        out = []
        for i in range(8):
            J = []
            for k in range(self.js.M):
                v = horner(self.C[i][k], t)
                J.append(v + ball0(self.tail(i, k, abs(t).upper())))
            out.append(J)
        return out

    def const_value_interval(self, I, deriv=0):
        """Constant jet component of state (deriv 0 or 1 in tau) over tau in ball I (subset [0,h])."""
        out = []
        ub = abs(I).upper()
        for i in range(8):
            c = self.C[i][0]
            if deriv == 0:
                v = horner(c, I)
            else:
                dc = [c[k] * k for k in range(1, len(c))]
                v = horner(dc, I)
            out.append(v + ball0(self.tail(i, 0, ub, deriv)))
        return out


# ---------------------------------------------------------------- reduced coordinates
def cross_c(Y):
    """q3*q1 = cross(x, y) for scalar state Y = [x1,x2,y1,y2,u1,u2,w1,w2]."""
    return Y[0] * Y[3] - Y[1] * Y[2]


def dcross_c(Y, dY):
    return dY[0] * Y[3] + Y[0] * dY[3] - dY[1] * Y[2] - Y[1] * dY[2]


def middle_letter(Y):
    """Which body is in the middle at a syzygy (Hristov labels): '2' (c), '3' (a), '1' (b) or None."""
    xx = Y[0] * Y[0] + Y[1] * Y[1]
    xy = Y[0] * Y[2] + Y[1] * Y[3]   # = q2*q1 ; middle c iff 0 < xy < xx
    if xy > 0 and xy < xx:
        return '2'
    if xy < 0:
        return '3'
    if xy > xx:
        return '1'
    return None


def section_to_state(js, z, E, mid='2', sgn=1):
    """z: 4 jets (q1,q2,p1,p2) on q3=0, energy E (arb), middle body `mid` (Hristov label: '2'=c: 0<q2<q1,
    '3'=a: q2<0, '1'=b: q2>q1), crossing direction sgn = sign(p3) = sign(dq3/dt).
    Returns 8 state jets [x1,x2,y1,y2,u1,u2,w1,w2] (x = r_b-r_a, y = r_c-r_a, u = x', w = y')."""
    q1, q2, p1, p2 = z
    J = js
    iq1 = jinv(J, q1)
    u = J.mul(q2, iq1)                       # q2/q1
    s2 = -1 if mid == '3' else 1             # sign of q2
    s12 = -1 if mid == '1' else 1            # sign of q1 - q2
    assert q1[0] > 0 and (q2[0] * s2 > 0) and ((q1[0] - q2[0]) * s12 > 0), 'section point / letter mismatch'
    # V = -1/q1 - 1/|q2| - 1/|q2-q1|
    V = J.lin([(-1, iq1), (-s2, jinv(J, q2)), (-s12, jinv(J, J.sub(q1, q2)))])
    K = J.lin([(1, J.mul(p1, p1)), (1, J.mul(p2, p2)), (1, J.mul(p1, p2))])
    rad = J.sub(J.sub([E] + [E * 0] * (J.M - 1), V), K)
    den = J.add(J.sub(J.mul(u, u), u), [arb(1)] + [arb(0)] * (J.M - 1))
    p3 = jsqrt(J, J.mul(rad, jinv(J, den)))
    if sgn < 0:
        p3 = J.scale(p3, -1)
    pxperp = J.scale(J.mul(u, p3), -1)       # -(q2 p3)/q1
    # frame e1 = (-1,0), e2 = (0,-1): x = (-q1, 0), y = (-q2, 0)
    zero = [arb(0)] * J.M
    x1 = J.scale(q1, -1); y1 = J.scale(q2, -1)
    # P_x = p1 e1 + pxperp e2 = (-p1, -pxperp); P_y = (-p2, -p3); u = 2P_x + P_y, w = P_x + 2P_y
    Px = (J.scale(p1, -1), J.scale(pxperp, -1)); Py = (J.scale(p2, -1), J.scale(p3, -1))
    u = [J.lin([(2, Px[i]), (1, Py[i])]) for i in range(2)]
    w = [J.lin([(1, Px[i]), (2, Py[i])]) for i in range(2)]
    return [x1, zero, y1, list(zero), u[0], u[1], w[0], w[1]]


def state_to_reduced(js, Y):
    J = js
    x1, x2, y1, y2, u1, u2, w1, w2 = Y
    third = arb(1) / 3
    # P_x = (2u - w)/3, P_y = (2w - u)/3
    Px = (J.scale(J.lin([(2, u1), (-1, w1)]), third), J.scale(J.lin([(2, u2), (-1, w2)]), third))
    Py = (J.scale(J.lin([(2, w1), (-1, u1)]), third), J.scale(J.lin([(2, w2), (-1, u2)]), third))
    q1 = jsqrt(J, J.add(J.mul(x1, x1), J.mul(x2, x2)))
    iq1 = jinv(J, q1)
    e1 = (J.mul(x1, iq1), J.mul(x2, iq1))
    e2 = (J.scale(e1[1], -1), e1[0])
    dot = lambda a, b: J.add(J.mul(a[0], b[0]), J.mul(a[1], b[1]))
    y = (y1, y2)
    q2 = dot(y, e1); q3 = dot(y, e2)
    p1 = dot(Px, e1); p2 = dot(Py, e1); p3 = dot(Py, e2)
    return q1, q2, q3, p1, p2, p3


# ---------------------------------------------------------------- full period map
def est_radius(step_C, p):
    """Heuristic radius of convergence from last Taylor coefficients of constant component."""
    best = 1e9
    for i in range(8):
        c = step_C[i][0]
        for k in (p - 2, p - 1, p):
            a = float(abs(c[k]).upper())
            if a > 0:
                best = min(best, a ** (-1.0 / k))
    return best


def count_roots(step, h, depth=0, maxdepth=40):
    """Certified syzygies (zeros of cross(x,y), constant component) for tau in (0, h].
    Returns list of (I, letter, direction). Raises if undecidable."""
    out = []
    stack = [(arb(0), h)]
    while stack:
        a, b = stack.pop()
        I = arb((a + b) / 2, ((b - a) / 2).upper())
        Y = step.const_value_interval(I)
        c = cross_c(Y)
        if not c.contains(0):
            continue
        dY = step.const_value_interval(I, deriv=1)
        dc = dcross_c(Y, dY)
        if not dc.contains(0):
            ca = cross_c(step.const_value_interval(arb(a)))
            cb = cross_c(step.const_value_interval(arb(b)))
            if a == 0 and ca.contains(0):
                # root at tau=0 belongs to the previous step (or is the start point); monotone here
                continue
            if (ca < 0 and cb > 0) or (ca > 0 and cb < 0):
                L = middle_letter(Y)
                if L is None:
                    pass  # refine
                else:
                    out.append((I, L, 1 if dc > 0 else -1))
                    continue
            elif (ca < 0 and cb < 0) or (ca > 0 and cb > 0):
                continue  # monotone and same sign at ends: no root
            elif cb.contains(0) and not ca.contains(0) and b == h:
                # root at the very end of the step: count it here, letter from interval
                L = middle_letter(Y)
                if L is not None:
                    out.append((I, L, 1 if dc > 0 else -1))
                    continue
        if (b - a) < arb(2) ** (-maxdepth) * h:
            raise RuntimeError('root counting failed at tau in [%s,%s]' % (a, b))
        m = arb(float((a + b) / 2))
        stack.append((m, b)); stack.append((a, m))
    out.sort(key=lambda r: float(r[0].mid()))
    return out


def period_map(js, z0, E, p=36, q=0.25, n_up=8, verbose=True, log=None, Rguess=0.05, every=50):
    """Integrate from section point jets z0 (4 jets) until the n_up-th upward crossing of q3=0.
    Returns dict with reduced coordinate jets at return, syzygy word, timing data."""
    Y = section_to_state(js, z0, E)
    t = arb(0)
    word = ['2']   # start: c in the middle (checked below)
    ups = 0
    nsteps = 0
    t0 = time.time()
    Rd = Rguess
    minr2 = 1e9
    while True:
        st = Step(js, Y, p, q, Rd)
        nsteps += 1
        h = st.h
        roots = count_roots(st, h)
        ups_here = [r for r in roots if r[2] > 0]
        if ups + len(ups_here) >= n_up:
            # final crossing inside this step: the (n_up - ups)-th upward root
            k = n_up - ups
            cnt = 0
            for r in roots:
                if r[2] > 0:
                    cnt += 1
                if cnt == k and r[2] > 0:
                    target = r
                    break
                word.append(r[1])
            res = final_crossing(js, st, target[0])
            res.update(dict(word=''.join(word), steps=nsteps, time=t + res['tau'], minr2=minr2,
                            wall=time.time() - t0))
            return res
        for r in roots:
            word.append(r[1])
        ups += len(ups_here)
        Y = st.value(h)
        t = t + h
        mr = min(float(s.lower()) for s in min_dist2_lower(js, Y[0:4]))
        minr2 = min(minr2, mr)
        # next step radius guess from series decay
        Rd = max(min(1.25 * st.Rd, 0.6 * est_radius(st.C, p)), 1e-9)
        rmax = max(float(c.rad()) for Jc in Y for c in Jc)
        if verbose and nsteps % every == 0:
            msg = 'step %d t=%.6f h=%.3e Rd=%.3e word=%s minr=%.4f maxrad=%.2e wall=%.1fs' % (
                nsteps, float(t.mid()), float(h), float(st.Rd), ''.join(word), mr ** 0.5, rmax, time.time() - t0)
            print(msg, flush=True)
            if log:
                log.write(msg + '\n'); log.flush()


def final_crossing(js, st, I):
    """Given a step and a certified isolating interval I (constant component) for a syzygy, compute the
    rigorous crossing time, the jet of the crossing time and the reduced-coordinate jets at the crossing.
    A fresh Taylor step is started at the approximate root tc, so the remaining offset sigma0 is tiny."""
    J = js
    p = st.p
    tc = I.mid()
    for _ in range(80):
        Y = [horner([c.mid() for c in st.C[i][0]], tc) for i in range(8)]
        dY = [horner([st.C[i][0][k].mid() * k for k in range(1, p + 1)], tc) for i in range(8)]
        f = cross_c(Y); df = dcross_c(Y, dY)
        tc = (tc - (f / df).mid()).mid()
    tc = arb(tc.mid())
    assert I.contains(tc)
    Yc = st.value(tc)                      # rigorous state at t_s + tc
    st2 = Step(js, Yc, p, st.q, st.Rd)     # fresh series at the approximate crossing
    rho = arb(2) ** (-ctx.prec // 2)
    for attempt in range(60):
        Iv = arb(0, rho)
        fm = cross_c(st2.const_value_interval(arb(0)))
        YI = st2.const_value_interval(Iv)
        dfI = dcross_c(YI, st2.const_value_interval(Iv, deriv=1))
        if not dfI.contains(0):
            N = -fm / dfI
            if Iv.contains_interior(N):
                break
        rho = rho * 16
    else:
        raise RuntimeError('interval Newton for crossing failed')
    assert I.contains(tc + Iv), 'crossing left the isolating interval'
    sig0 = N
    ub = abs(sig0).upper()
    # per-derivative tail bounds, max over jet monomials, for each component
    Bm = [[max((st2.tail(i, k, ub, m) for k in range(J.M)), key=lambda v: float(v.upper())) for m in range(5)]
          for i in range(8)]

    def eval_at(sig):
        nil = sum((abs(c).upper() for c in sig[1:]), arb(0))
        tau = list(sig)
        Ys, dYs = [], []
        for i in range(8):
            coef_jets = [[st2.C[i][k][m] for k in range(J.M)] for m in range(p + 1)]
            S = coef_jets[p]
            for m in range(p - 1, -1, -1):
                S = J.add(J.mul(S, tau), coef_jets[m])
            dcoef = [[st2.C[i][k][m] * m for k in range(J.M)] for m in range(1, p + 1)]
            dS = dcoef[-1]
            for m in range(p - 2, -1, -1):
                dS = J.add(J.mul(dS, tau), dcoef[m])
            # tail of the composite jet: sum_{m<=3} d^m T(sig0) sig_n^m / m!  (and m+1 for the derivative)
            tv = sum((Bm[i][m] * nil ** m for m in range(4)), arb(0))
            td = sum((Bm[i][m + 1] * nil ** m for m in range(4)), arb(0))
            Ys.append([x + ball0(tv.upper()) for x in S])
            dYs.append([x + ball0(td.upper()) for x in dS])
        return Ys, dYs

    sig = [sig0] + [arb(0)] * (J.M - 1)
    for it in range(3):
        Ys, dYs = eval_at(sig)
        G = jet_cross(J, Ys)
        dG = jet_dcross(J, Ys, dYs)
        sig = J.sub(sig, J.mul(G, jinv(J, dG)))
        sig[0] = sig0
    Ys, dYs = eval_at(sig)
    q1, q2, q3, p1, p2, p3 = state_to_reduced(J, Ys)
    return dict(tau=tc + sig0, sigma=sig, red=(q1, q2, p1, p2), q3=q3, p3=p3, state=Ys)


def jet_cross(J, Y):
    return J.sub(J.mul(Y[0], Y[3]), J.mul(Y[1], Y[2]))


def jet_dcross(J, Y, dY):
    return J.lin([(1, J.mul(dY[0], Y[3])), (1, J.mul(Y[0], dY[3])), (-1, J.mul(dY[1], Y[2])), (-1, J.mul(Y[1], dY[2]))])


def section_jets(js, center, radius=0):
    """Initial jets z = center (+ ball radius) + delta_i."""
    z = []
    for i in range(4):
        J = [arb(center[i], radius)] + [arb(0)] * (js.M - 1)
        if js.N >= 1:
            e = [0] * 4; e[i] = 1
            J[js.idx[tuple(e)]] = arb(1)
        z.append(J)
    return z


def segment_map(js, z0, E, mid, sgn, p=40, q=0.25, Rguess=0.03, verbose=False, every=100):
    """Rigorous jets of the section-to-section map from syzygy (mid, sgn) to the next syzygy."""
    Y = section_to_state(js, z0, E, mid, sgn)
    t = arb(0)
    nsteps = 0
    t0 = time.time()
    Rd = Rguess
    minr2 = 1e9
    maxrad = []
    while True:
        st = Step(js, Y, p, q, Rd)
        nsteps += 1
        roots = count_roots(st, st.h)
        if roots:
            target = roots[0]
            assert target[2] == -sgn, 'crossing direction does not alternate'
            res = final_crossing(js, st, target[0])
            res.update(dict(letter=target[1], dir=target[2], steps=nsteps, time=t + res['tau'], minr2=minr2,
                            wall=time.time() - t0, maxrad=maxrad))
            return res
        Y = st.value(st.h)
        t = t + st.h
        minr2 = min(minr2, min(float(v.lower()) for v in min_dist2_lower(js, Y[0:4])))
        Rd = max(min(1.25 * st.Rd, 0.6 * est_radius(st.C, p)), 1e-9)
        if verbose and nsteps % every == 0:
            rm = max(float(c.rad()) for Jc in Y for c in Jc)
            print('  step %d t=%.5f h=%.2e maxrad=%.2e wall=%.1f' % (nsteps, float(t.mid()), float(st.h), rm,
                                                                      time.time() - t0), flush=True)
