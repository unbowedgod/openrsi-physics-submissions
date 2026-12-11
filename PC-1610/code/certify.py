"""Rigorous enclosure of the PC-1610 trial ratio B for an integer-tick radial shell file (Arb ball arithmetic).

Input: {"shells": [[r_tick, m_tick], ...]}, ticks 1e-12, radii strictly increasing, last radius 10^12,
masses nonnegative integers summing to 2*10^12. Uniform density on each shell r_{i-1}<|x|<r_i.

  H = D/2 = sum_i 3 b_i (Mb_i I2_i + b_i (I5_i - r_{i-1}^3 I2_i)),  b_i = m_i/V_i     (exact rationals)
  J = (3/(4 pi))^{1/3} sum_i m_i b_i^{1/3}                                            (Arb)
  W = int_0^1 dt / (q(t) + q(2-t)),  q(t)^3 = r_{i-1}^3 + (t - Mb_i)/b_i on shell i  (acb.integral,
      one call per piece between consecutive breakpoints {M_i} U {2 - M_j}; principal cube roots,
      holomorphy checked by Re(arg) > 0 on every ball; the piece at t=0 uses t = c u^3)
  B = (H - W) / (A3 J),  A3 = (3/4)(3/pi)^{1/3}.
Every term is an Arb ball, so the printed interval rigorously contains B.
"""
import json, sys, time
from flint import arb, acb, fmpq, ctx

T = 10**12


def read(path, kmax=None):
    d = json.load(open(path))
    rows = d["shells"]
    assert isinstance(rows, list) and rows
    if kmax:
        assert len(rows) <= kmax, "too many shells"
    R, Mt = [], []
    for row in rows:
        assert isinstance(row, list) and len(row) == 2
        a, b = row
        assert type(a) is int and type(b) is int, "integer ticks required"
        R.append(a); Mt.append(b)
    assert all(x > 0 for x in R) and all(y > x for x, y in zip(R, R[1:])), "radii must increase"
    assert R[-1] == T, "outer radius must be 1"
    assert all(y >= 0 for y in Mt) and sum(Mt) == 2 * T, "masses must be >=0 and sum to 2"
    return R, Mt


def certify(R, Mt, prec=128, verbose=True):
    ctx.prec = prec
    K = len(R)
    r = [fmpq(x, T) for x in R]
    m = [fmpq(x, T) for x in Mt]
    r0 = [fmpq(0)] + r[:-1]
    V = [r[i] ** 3 - r0[i] ** 3 for i in range(K)]
    Mb, M, s = [], [], fmpq(0)
    for i in range(K):
        Mb.append(s); s += m[i]; M.append(s)
    assert M[-1] == 2
    # H, exact per shell, summed in Arb
    H = arb(0)
    for i in range(K):
        if m[i] == 0:
            continue
        b = m[i] / V[i]
        I2 = (r[i] ** 2 - r0[i] ** 2) / 2
        I5 = (r[i] ** 5 - r0[i] ** 5) / 5
        H += arb(3 * b * (Mb[i] * I2 + b * (I5 - r0[i] ** 3 * I2)))
    # J
    kappa = (arb(3) / (4 * arb.pi())).root(3)
    J = arb(0)
    for i in range(K):
        if m[i] != 0:
            J += arb(m[i]) * arb(m[i] / V[i]).root(3)
    J *= kappa
    # W
    brk = {fmpq(0), fmpq(1)}
    for x in M:
        if 0 < x < 1:
            brk.add(x)
        if 1 < x < 2:
            brk.add(2 - x)
    brk = sorted(brk)
    pos = [i for i in range(K) if m[i] != 0]

    def shell_of(lo, hi):
        # positive-mass shell i with Mb_i <= lo < hi <= M_i (binary search over positive shells)
        a, b = 0, len(pos) - 1
        while a < b:
            c = (a + b) // 2
            if M[pos[c]] < hi:
                a = c + 1
            else:
                b = c
        i = pos[a]
        assert Mb[i] <= lo and hi <= M[i]
        return i

    def coef(i):
        # Q(t) = A + S t on shell i
        S = V[i] / m[i]
        return r0[i] ** 3 - Mb[i] * S, S

    W = arb(0)
    nan = acb("nan")
    tol = arb(2) ** (-(prec - 20))
    t0 = time.time()
    for k in range(len(brk) - 1):
        lo, hi = brk[k], brk[k + 1]
        i = shell_of(lo, hi)
        j = shell_of(2 - hi, 2 - lo)
        Ai, Si = coef(i)
        Aj, Sj = coef(j)
        # second root argument: Q_j(2 - t) = (Aj + 2 Sj) - Sj t
        Ci, Di = acb(arb(Ai)), acb(arb(Si))
        Cj, Dj = acb(arb(Aj + 2 * Sj)), acb(arb(-Sj))
        if lo == 0 and Ai == 0:
            c = acb(arb(hi))
            def f(u, an, c=c, Di=Di, Cj=Cj, Dj=Dj):
                t = c * u ** 3
                z2 = Cj + Dj * t
                if an and not (z2.real > 0):
                    return nan
                # q_i(t) = (Si c)^{1/3} u exactly (entire in u)
                return 3 * c * u ** 2 / ((Di * c).root(3) * u + z2.root(3))
            v = acb.integral(f, 0, 1, rel_tol=tol, abs_tol=tol)
        else:
            def f(t, an, Ci=Ci, Di=Di, Cj=Cj, Dj=Dj):
                z1 = Ci + Di * t
                z2 = Cj + Dj * t
                if an and not (z1.real > 0 and z2.real > 0):
                    return nan
                return 1 / (z1.root(3) + z2.root(3))
            v = acb.integral(f, acb(arb(lo)), acb(arb(hi)), rel_tol=tol, abs_tol=tol)
        assert v.imag.contains(0) and v.real.is_finite()
        W += v.real
    A3 = arb(3) / 4 * (arb(3) / arb.pi()).root(3)
    Bv = (H - W) / (A3 * J)
    if verbose:
        print("K=%d pieces=%d W-time=%.1fs" % (K, len(brk) - 1, time.time() - t0))
    return H, W, J, Bv


if __name__ == "__main__":
    path = sys.argv[1]
    prec = int(sys.argv[2]) if len(sys.argv) > 2 else 128
    R, Mt = read(path)
    H, W, J, Bv = certify(R, Mt, prec)
    print("H =", H.str(25, radius=True))
    print("W =", W.str(25, radius=True))
    print("J =", J.str(25, radius=True))
    print("B =", Bv.str(25, radius=True))
    lo, hi = Bv.lower(), Bv.upper()
    print("B_lower =", lo.str(20, radius=False), " B_upper =", hi.str(20, radius=False))
    print("radius(B) =", Bv.rad().str(3, radius=False))
