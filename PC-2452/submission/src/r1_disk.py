"""R1 flat disk: the Kalnajs/Maclaurin disk is an exact fixed point of the flat mass-preserving map T.

Checks (mpmath, 40 digits; numerical evidence for the analytic proof in README):
 1. in-plane potential of Sigma = s0 sqrt(1-r^2/R^2) from arXiv:1406.7163 eq. (UK)
       U(r) = -4 int_0^inf s Sigma(s)/(r+s) K(2 sqrt(rs)/(r+s)) ds
    equals the closed forms (DLMF 10.22.19 + 10.22.56):
       r<=R: U = -(pi^2 s0/(4R)) (2R^2 - r^2)
       r>=R: U = -(pi^2 s0 R/4) * (8/(3 pi)) (R/r) 2F1(1/2,1/2;5/2;R^2/r^2)
 2. T(Sigma*) = Sigma* for Phi = (E0-E)_+^(-1/2), M=0.3, E0=-0.1 (the Fig. 1 mass and cut-off).
 3. the velocity integral of Phi(E) (1+g(Lz)) with g = sign(Lz) equals that of Phi(E)
    (odd Lz-factors do not change rho~), by direct 2D quadrature at sample points.
"""
import json
import mpmath as mp

mp.mp.dps = 40
pi = mp.pi


def U_UK(r, s0, R):
    def f(s):
        m = min(4 * r * s / (r + s) ** 2, 1 - mp.mpf(10) ** (2 - mp.mp.dps))  # rounding guard at s = r
        return s * s0 * mp.sqrt(max(1 - (s / R) ** 2, 0)) / (r + s) * mp.ellipk(m)
    pts = [0, r, R] if r < R else [0, R]
    return -4 * mp.quad(f, sorted(set(pts)))


def U_closed(r, s0, R):
    if r <= R:
        return -(pi ** 2 * s0 / (4 * R)) * (2 * R ** 2 - r ** 2)
    return -(pi ** 2 * s0 * R / 4) * (8 / (3 * pi)) * (R / r) * mp.hyp2f1(0.5, 0.5, 2.5, (R / r) ** 2)


out = {}
# 1. potential identity at R=1, s0=1
errs = []
for r in [mp.mpf(x) for x in ("0", "0.1", "0.37", "0.5", "0.81", "0.99", "1", "1.01", "1.5", "2.7", "10")]:
    a, b = U_UK(r, 1, 1), U_closed(r, 1, 1)
    errs.append(float(abs(a - b)))
out["potential_max_abs_err"] = max(errs)
# exterior monotone: closed form increasing for r > 1 (spot check, proof is analytic)
vals = [U_closed(mp.mpf(1) + mp.mpf(j) / 10, 1, 1) for j in range(0, 60)]
out["exterior_increasing_samples"] = all(vals[i] < vals[i + 1] for i in range(len(vals) - 1))

# 2. Fig.1 mass and cut-off
M, E0 = mp.mpf("0.3"), mp.mpf("-0.1")
R = 3 * pi * M / (8 * abs(E0))
s0 = 32 * E0 ** 2 / (3 * pi ** 3 * M)
Sig = lambda r: s0 * mp.sqrt(1 - (r / R) ** 2) if r < R else mp.mpf(0)
mass = 2 * pi * mp.quad(lambda r: Sig(r) * r, [0, R])
out["R"], out["sigma0"], out["mass"] = float(R), float(s0), float(mass)
out["U(R)-E0"] = float(U_UK(R, s0, R) - E0)
# rho~ = 4 pi (E0 - U)_+^(1/2), normalised to mass M
U = lambda r: U_closed(r, s0, R)
rt = lambda r: 4 * pi * mp.sqrt(max(E0 - U(r), 0))
mt = 2 * pi * mp.quad(lambda r: rt(r) * r, [0, R])  # rho~ = 0 for r >= R (U >= E0 there)
A = M / mt
grid = [R * mp.mpf(j) / 50 for j in range(0, 50)] + [R * mp.mpf(j) / 10 for j in range(10, 31)]
out["max|T(S)-S|"] = float(max(abs(A * rt(r) - Sig(r)) for r in grid))
out["max|T(S)-S| using U from (UK)"] = float(max(abs(A * 4 * pi * mp.sqrt(max(E0 - U_UK(r, s0, R), 0)) - Sig(r))
                                                for r in grid[::5]))

# 3. odd Lz factor: Phi_g(E,Lz) = (E0-E)_+^(-1/2) * (1 + sign(Lz)) at x = (r, 0), Lz = r v2
mp.mp.dps = 20
def rho_tilde(r, g):
    w = E0 - U(r)
    vmax = mp.sqrt(2 * w)
    # polar velocity coords (v, a): Lz = r v sin a ; substitute v = vmax sin(u) to remove the edge singularity
    def inner(u):
        v = vmax * mp.sin(u)
        # (w - v^2/2)^(-1/2) v dv = (w cos^2 u)^(-1/2) v vmax cos u du = v vmax / sqrt(w) du
        base = v * vmax / mp.sqrt(w)
        return base * mp.quad(lambda a: 1 + g(r * v * mp.sin(a)), [0, pi, 2 * pi])
    return mp.quad(inner, [0, pi / 2])
sgn = lambda L: mp.sign(L)
zero = lambda L: mp.mpf(0)
d = []
for r in [R * mp.mpf(x) for x in ("0.2", "0.5", "0.9")]:
    a, b, c = rho_tilde(r, zero), rho_tilde(r, sgn), 4 * pi * mp.sqrt(E0 - U(r))
    d.append([float(a), float(b), float(c)])
out["rho~ (g=0, g=sign, 4pi sqrt(E0-U)) at r/R=.2,.5,.9"] = d
print(json.dumps(out, indent=1))
