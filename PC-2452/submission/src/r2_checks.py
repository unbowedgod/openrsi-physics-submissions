"""R2 red team, non-rigorous high-precision cross-checks (mpmath), independent of R1 code.

A. Spherical: build rho* from a Lane-Emden solution (mpmath odefun, own series start), then apply the
   paper's operator literally (2412.01544 Sect. 3): U_rho(r) = -(4pi/r) int_0^r rho s^2 - 4pi int_r^1 rho s,
   rho~ = c_k (-1-U)_+^(k+3/2), T = rho~ / int rho~. Report max |T(rho*) - rho*| / max rho* and
   the mass / boundary values.
B. Flat disk: in-plane potential of sigma0 sqrt(1-|y|^2/R^2) by direct 2D quadrature in polar
   coordinates centred at x (the 1/|x-y| kernel cancels the Jacobian), compared with the closed form.
"""
import json
import mpmath as mp

mp.mp.dps = 30
pi = mp.pi


def lane_emden(n):
    """theta and theta' on [x0, xi1]; series start theta = 1 - x^2/6 + n x^4/120."""
    x0 = mp.mpf("1e-4")
    th0 = 1 - x0 ** 2 / 6 + n * x0 ** 4 / 120
    ph0 = -x0 / 3 + n * x0 ** 3 / 30
    f = mp.odefun(lambda x, y: [y[1], -(max(y[0], 0) ** n) - 2 * y[1] / x], x0, [th0, ph0])
    # first zero by secant on theta
    xi1 = mp.findroot(lambda x: f(x)[0], guess[n])
    return f, xi1


guess = {2.0: 4.35, 2.5: 5.36, 3.0: 6.9, 4.5: 31.8}
out = {"spherical": []}
for k in [0.5, 1.0, 1.5, 3.0]:
    n = mp.mpf(k) + mp.mpf(3) / 2
    f, xi1 = lane_emden(float(n))
    m1 = -xi1 ** 2 * f(xi1)[1]
    lam = xi1 / m1
    a = xi1 ** 2 / (4 * pi * lam ** (n - 1))
    th = lambda xx: f(xx)[0] if xx > mp.mpf("1e-4") else 1 - xx ** 2 / 6
    rho = lambda r: a * lam ** n * max(th(xi1 * r), 0) ** n
    mp.mp.dps = 15
    mass = 4 * pi * mp.quad(lambda s: rho(s) * s * s, [0, 0.5, 1])

    def U(r):
        inner = mp.quad(lambda s: rho(s) * s * s, [0, r]) if r > 0 else 0
        outer = mp.quad(lambda s: rho(s) * s, [r, 1])
        return -(4 * pi / r) * inner - 4 * pi * outer if r > 0 else -4 * pi * outer
    ck = 4 * pi * mp.sqrt(2) * mp.beta(k + 1, 1.5)
    rs = [mp.mpf(j) / 12 for j in range(0, 12)]
    Us = [U(r) for r in rs]
    rt = [ck * max(-1 - u, 0) ** n for u in Us]
    norm = 4 * pi * mp.quad(lambda s: ck * max(-1 - U(s), 0) ** n * s * s, [0, 0.5, 1])
    err = max(abs(rt[i] / norm - rho(rs[i])) for i in range(len(rs))) / rho(0)
    out["spherical"].append(dict(k=k, n=float(n), xi1=float(xi1), m1=float(m1), lam=float(lam),
                                 rho_c=float(rho(0)), mass=float(mass), U1=float(U(mp.mpf(1))),
                                 rel_err_T_fixed=float(err)))
    mp.mp.dps = 30

# B. disk potential by 2D polar quadrature centred at x
mp.mp.dps = 20
R, s0 = mp.mpf(1), mp.mpf(1)
def U2d(r):
    # int_0^{2pi} int_0^{rho_max} sigma(x + rho e) d rho d phi,  x = (r, 0)
    def g(phi):
        c = mp.cos(phi)
        rmax = -r * c + mp.sqrt(R ** 2 - r ** 2 + (r * c) ** 2) if r < R else None
        return mp.quad(lambda q: s0 * mp.sqrt(max(1 - (r ** 2 + 2 * r * q * c + q ** 2) / R ** 2, 0)), [0, rmax])
    return -mp.quad(g, [0, pi, 2 * pi])
closed = lambda r: -(pi ** 2 * s0 / (4 * R)) * (2 * R ** 2 - r ** 2)
out["disk_2d_quadrature"] = [[float(r), float(U2d(r)), float(closed(r))] for r in [mp.mpf(x) for x in ("0", "0.3", "0.6", "0.9")]]
print(json.dumps(out, indent=1))
