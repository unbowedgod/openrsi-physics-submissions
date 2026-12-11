"""Exact unimodular eigen-operators of T (BKP Prop. 2 and SM), verified in exact integer arithmetic.

An operator A on (C^2)^{x t} with [A, M_x] = [A, M_z] = 0 and U A U = s A (s = +-1) satisfies
T|A> = s|A> for every sigma, hbar:  O|A> = |A> because [A, M_z] = 0;  exp(-i hbar M_z) commutes with A;
U A U = s A;  exp(-i pi/4 M_x) commutes with A.  (W A W^+ = s A, so T|A> = s|A>.)

Families used (BKP notation):
  - projectors onto D_t sectors (polynomials in Pi and R): eigenvalue +1, one per sector label;
  - Z  = |psi><psi|, psi = prod_{tau<=t/2} (singlet on (tau, tau+t/2)), even t >= 2: eigenvalue +1;
  - Z' = rank-3 projector on the spin-1 triplet psi_beta (t = 8): eigenvalue +1;
  - A+- = |psi_+><psi_-|, |psi_-><psi_+| (t = 6): psi_+ = R-odd zero-momentum vector, psi_- = psi: eigenvalue -1.
The exact checks are done on integer vectors; the projectors onto sectors commute with M_a and U
because Pi and R are site permutations (checked too).
"""
import numpy as np
from kim_cert import chain_data, popcount


def Mx_apply(v, t):
    """M_x v for integer vector v (exact int64 / object)"""
    N = 1 << t
    s = np.arange(N)
    out = np.zeros_like(v)
    for tau in range(t):
        out = out + v[s ^ (1 << tau)]
    return out


def spin_state(bits_updown, t):
    """basis index for a string like 'uudd...' (site 1 first); bit tau = 1 means down"""
    idx = 0
    for tau, c in enumerate(bits_updown):
        if c == "d":
            idx |= 1 << tau
    return idx


def singlet_psi(t, cd):
    """integer vector prop. to prod_{tau=1}^{t/2} (1 - P_{tau,tau+t/2}) |d..d u..u>"""
    N = cd["N"]
    v = np.zeros(N, dtype=np.int64)
    h = t // 2
    for c in range(1 << h):
        idx = 0
        sign = 1
        for tau in range(h):
            if (c >> tau) & 1:          # swapped pair: site tau up, site tau+h down
                idx |= 1 << (tau + h)
                sign = -sign
            else:                        # site tau down, site tau+h up
                idx |= 1 << tau
        v[idx] += sign
    return v


def Y0_apply(v, cd, t):
    """t * Y_0 v = sum_j Pi^j v (integer)"""
    out = np.zeros_like(v)
    w = v.copy()
    inv = np.argsort(cd["shift"])
    for _ in range(t):
        out = out + w
        w = w[inv]                       # (Pi w)[shift[s]] = w[s]
    return out


def check_singlet(v, t, cd):
    return (not np.any(Mx_apply(v, t))) and (not np.any(cd["mz"] * v))


def _rref_nullspace(M):
    """exact nullspace (list of integer vectors) of an integer matrix M (rows x n) via Fractions"""
    from fractions import Fraction
    from math import lcm, gcd
    rows = [[Fraction(int(x)) for x in r] for r in M]
    n = len(rows[0]) if rows else 0
    piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        pv = rows[r][c]
        rows[r] = [x / pv for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] != 0:
                f = rows[i][c]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
        piv.append(c)
        r += 1
        if r == len(rows):
            break
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [Fraction(0)] * n
        v[f] = Fraction(1)
        for i, c in enumerate(piv):
            v[c] = -rows[i][f]
        D = 1
        for x in v:
            D = lcm(D, x.denominator)
        iv = [int(x * D) for x in v]
        g = 0
        for x in iv:
            g = gcd(g, abs(x))
        basis.append([x // g for x in iv])
    return basis


def singlets_1d(t, cd):
    """Exact integer bases of spin singlets (M_x v = M_z v = 0) in every one-dimensional D_t sector
    (k=0 or k=t/2, R = +-1), split by the U eigenvalue. Returns list of (sector, u, vector)."""
    from kim_cert import orbits
    N = cd["N"]
    orbs = orbits(t, cd)
    orb_of = {}
    for i, o in enumerate(orbs):
        for n, x in enumerate(o):
            orb_of[x] = (i, n)
    out = []
    ks = [("0", 0)] + ([("h", t // 2)] if t % 2 == 0 else [])
    for tag, k in ks:
        for par in (+1, -1):
            for uval in (+1, -1):
                cols = []
                done = set()
                for i, o in enumerate(orbs):
                    p = len(o)
                    if (k * p) % t or i in done or cd["mz"][o[0]] != 0 or cd["u"][o[0]] != uval:
                        continue
                    v = np.zeros(N, dtype=np.int64)
                    for n, x in enumerate(o):
                        v[x] += (-1) ** n if k else 1
                    j_orb, j = orb_of[int(cd["rev"][o[0]])]
                    done.add(i); done.add(j_orb)
                    Rv = np.zeros(N, dtype=np.int64)
                    Rv[cd["rev"]] = v
                    w = v + par * Rv
                    if np.any(w):
                        g = np.gcd.reduce(np.abs(w[w != 0]))
                        cols.append(w // g)
                if not cols:
                    continue
                Bm = np.array(cols).T                    # N x c, integer
                MxB = np.array([Mx_apply(Bm[:, c], t) for c in range(Bm.shape[1])]).T
                nz = np.where(np.any(MxB != 0, axis=1))[0]
                ns = _rref_nullspace(MxB[nz]) if len(nz) else [[int(c == i) for c in range(Bm.shape[1])] for i in range(Bm.shape[1])]
                for c in ns:
                    v = Bm @ np.array(c, dtype=np.int64)
                    ok = check_singlet(v, t, cd) and np.array_equal(cd["u"] * v, uval * v) \
                        and np.array_equal(v[cd["shift"]], ((-1) if k else 1) * v) \
                        and np.array_equal(v[cd["rev"]], par * v)
                    assert ok
                    out.append(((tag, par), uval, v))
    return out


def exact_operators(t, cd=None):
    """Return list of (name, sign, A_float (N x N complex)) and a log of exact checks."""
    if cd is None:
        cd = chain_data(t)
    N = cd["N"]
    log = []
    ops = []
    u = cd["u"]
    # permutations commute with M_x and U (exact check on generators)
    Pi = np.zeros((N, N), dtype=np.int64); Pi[cd["shift"], np.arange(N)] = 1
    Rm = np.zeros((N, N), dtype=np.int64); Rm[cd["rev"], np.arange(N)] = 1
    Mx = np.zeros((N, N), dtype=np.int64)
    for tau in range(t):
        Mx[np.arange(N) ^ (1 << tau), np.arange(N)] += 1
    Mz = np.diag(cd["mz"])
    Um = np.diag(u)
    for name, G in (("Pi", Pi), ("R", Rm)):
        ok = all(not np.any(G @ M - M @ G) for M in (Mx, Mz, Um))
        log.append("%s commutes with M_x, M_z, U exactly: %s" % (name, ok))
        assert ok
    if t % 2 == 0:
        psi = singlet_psi(t, cd)
        ok = check_singlet(psi, t, cd) and np.array_equal(u * psi, -psi) and np.array_equal(psi[cd["shift"]], -psi) \
            and np.array_equal(psi[cd["rev"]], (-1) ** (t // 2) * psi)
        log.append("t=%d singlet psi (BKP eq. psi): M_x psi = M_z psi = 0, U psi = -psi, Pi psi = -psi, "
                   "R psi = (-1)^(t/2) psi: %s" % (t, ok))
        assert ok
    # every pair of exact singlets a, b in one-dimensional sectors with U a = u_a a, U b = u_b b gives
    # A = |a><b| with [A, M_alpha] = 0 and U A U = u_a u_b A  (eigenvalue u_a u_b of T)
    sing = singlets_1d(t, cd)
    log.append("t=%d exact singlets in 1-dim sectors: %s" % (t, [(s[0], s[1], int(s[2] @ s[2])) for s in sing]))
    # orthonormalise within each (sector, u) group (floating point, exactness is per vector above)
    groups = {}
    for sec, uval, v in sing:
        groups.setdefault((sec, uval), []).append(v.astype(float))
    onb = []
    for key, vs in groups.items():
        Q, _ = np.linalg.qr(np.array(vs).T)
        for c in range(Q.shape[1]):
            onb.append((key, Q[:, c]))
    for (ka, a) in onb:
        for (kb, b) in onb:
            ops.append(("singlet%s%+d|%s%+d" % (ka[0], ka[1], kb[0], kb[1]), ka[1] * kb[1],
                        np.outer(a, b).astype(complex)))
    if t == 8:
        st = lambda s: spin_state(s, t)
        def vec(terms):
            v = np.zeros(N, dtype=np.int64)
            for sgn, s in terms:
                v[st(s)] += sgn
            return Y0_apply(v, cd, t)
        # BKP SM eq. for the triplet (site 1 leftmost)
        # BKP SM eq. for the triplet (site 1 leftmost), without the sqrt2 / 2 prefactors
        p1 = vec([(1, "uududddd"), (-1, "uudduddd"), (1, "uudddudd"), (-1, "uuddddud")])
        p0 = vec([(1, "uudududd"), (-1, "uuddudud")])
        pm = vec([(1, "dduduuuu"), (-1, "dduuduuu"), (1, "dduuuduu"), (-1, "dduuuudu")])
        trip = [p1, p0, pm]
        ok = True
        for b, (beta, p) in enumerate(zip((1, 0, -1), trip)):
            ok &= np.array_equal(cd["mz"] * p, -2 * beta * p)
            ok &= np.array_equal(u * p, -((-1) ** beta) * p)
        # span invariant under M_x: rational coefficients, exact integer check
        from fractions import Fraction
        from math import lcm
        B = np.array(trip, dtype=float).T
        for p in trip:
            q = Mx_apply(p, t)
            c, *_ = np.linalg.lstsq(B, q.astype(float), rcond=None)
            fr = [Fraction(float(x)).limit_denominator(100000) for x in c]
            D = 1
            for f in fr:
                D = lcm(D, f.denominator)
            rhs = sum(int(f * D) * trip[i] for i, f in enumerate(fr))
            ok &= np.array_equal(D * q, rhs)
        # R-odd, zero momentum
        for p in trip:
            ok &= np.array_equal(p[cd["shift"]], p) and np.array_equal(p[cd["rev"]], -p)
        log.append("t=8 triplet psi_beta: M_z psi_b = -2b psi_b, U psi_b = -(-1)^b psi_b, span M_x-invariant, "
                   "Pi = +1, R = -1: %s; norms^2 = %s" % (ok, [int(p @ p) for p in trip]))
        assert ok
        Zp = sum(np.outer(p, p).astype(float) / float(p @ p) for p in trip)
        ops.append(("Z'", +1, Zp.astype(complex)))
    return ops, log
