"""R2 red team: independent enclosure of the Lane-Emden first zero, different library and method.

mpmath.iv (not arb). No Taylor series, no Lohner. Monotone-operator method:
  theta = F(theta) := 1 - K[(theta_+)^n],  (K g)(x) = int_0^x t (1 - t/x) g(t) dt,  kernel >= 0.
F reverses order, so Lo <= theta <= Hi implies F(Hi) <= theta <= F(Lo). F(g) is decreasing in x,
so on a cell [x_i, x_{i+1}] its sup is the value at x_i and its inf the value at x_{i+1}.
Start Hi = 1 (theta <= 1 always), iterate, intersect. Cells with Hi < 0 / Lo > 0 locate xi_1.
"""
import sys, json
from mpmath import iv, mpf

iv.prec = 80


def certify(n, X, N, iters=600):
    # n may be a number or a pair (nlo, nhi): for 0 < v <= 1, v^n is decreasing in n,
    # so upper bounds of theta_+^n use nlo and lower bounds use nhi.
    nlo, nhi = (n, n) if not isinstance(n, (tuple, list)) else n
    n_lo_iv, n_hi_iv = iv.mpf(nlo), iv.mpf(nhi)
    xs = [iv.mpf(X) * i / N for i in range(N + 1)]
    w2 = [(xs[i + 1] ** 2 - xs[i] ** 2) / 2 for i in range(N)]
    w3 = [(xs[i + 1] ** 3 - xs[i] ** 3) / 3 for i in range(N)]
    Hi = [iv.mpf(1)] * N
    Lo = [iv.mpf(-1e9)] * N

    def K_nodes(g):  # enclosures of (K g)(x_j) for j = 0..N, g piecewise constant (points)
        out = [iv.mpf(0)]
        A = iv.mpf(0); B = iv.mpf(0)
        for i in range(N):
            A += g[i] * w2[i]; B += g[i] * w3[i]
            out.append(A - B / xs[i + 1])
        return out

    def powp(v, e):  # (v_+)^e as an interval, v a point interval <= 1
        if v <= 0:
            return iv.mpf(0)
        return v ** e

    for it in range(iters):
        gH = [powp(h, n_lo_iv).b for h in Hi]            # upper bounds of theta_+^n per cell
        gL = [powp(l, n_hi_iv).a for l in Lo]
        KH, KL = K_nodes(gH), K_nodes(gL)
        newLo = [(1 - KH[i + 1]).a for i in range(N)]   # inf of F(Hi) on cell i
        newHi = [(1 - KL[i]).b for i in range(N)]       # sup of F(Lo) on cell i
        ch = 0
        for i in range(N):
            if newLo[i] > Lo[i]: Lo[i] = newLo[i]; ch += 1
            if newHi[i] < Hi[i]: Hi[i] = newHi[i]; ch += 1
        if ch == 0:
            break
    # locate xi_1
    j = 0
    while j < N and Lo[j] > 0:
        j += 1                      # theta > 0 on [0, x_j]
    i = next((i for i in range(N) if Hi[i] < 0), None)  # theta < 0 on cell i -> xi_1 <= x_i
    if i is None or j == 0:
        return dict(n=n, ok=False, iters=it + 1)
    lo_xi, hi_xi = xs[j].a, xs[i].b
    # m1 = int_0^xi1 t^2 theta^n dt
    m_lo = sum((gL[c] * w3[c] for c in range(j)), iv.mpf(0)).a
    m_hi = sum((gH[c] * w3[c] for c in range(i)), iv.mpf(0)).b
    return dict(n=n, ok=True, xi1=[float(lo_xi), float(hi_xi)], m1=[float(m_lo), float(m_hi)],
                iters=it + 1, cells=N)


if __name__ == "__main__":
    cases = [(1.0, 4, 400), (1.5, 4.5, 450), (2.0, 5, 500), (2.5, 6, 600), (3.0, 8, 800),
             (3.5, 11, 1100), (4.0, 17, 1700), (4.5, 34, 3400)]
    if len(sys.argv) > 1:
        cases = [c for c in cases if str(c[0]) in sys.argv[1:]]
    for n, X, N in cases:
        print(json.dumps(certify(n, X, N)), flush=True)
