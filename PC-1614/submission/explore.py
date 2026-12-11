"""Non-rigorous float exploration of the bcc OCP dynamical matrix D(q) (unit density, unit mass and charge, alpha = sqrt(pi)).
D(q) = sum_{R!=0} Hess f(R) (1 - cos 2 pi q.R) + 4 pi sum_g P(q+g) e^{-pi|q+g|^2} - 4 pi sum_{g!=0} P(g) e^{-pi g^2}."""
import numpy as np, itertools
from scipy.special import erfc
s = 2 ** (-2 / 3); al = 2 ** (1 / 3)
pts = np.array([m for m in itertools.product(range(-12, 13), repeat=3) if m[0] % 2 == m[1] % 2 == m[2] % 2 and m != (0, 0, 0)], float) * s
pts = pts[np.linalg.norm(pts, axis=1) < 6.0]
r = np.linalg.norm(pts, axis=1); rh = pts / r[:, None]
e = np.exp(-np.pi * r * r); ec = erfc(np.sqrt(np.pi) * r)
f1 = -ec / r**2 - 2 * e / r; f2 = 2 * ec / r**3 + 4 * e / r**2 + 4 * np.pi * e
HF = f2[:, None, None] * rh[:, :, None] * rh[:, None, :] + (f1 / r)[:, None, None] * (np.eye(3)[None] - rh[:, :, None] * rh[:, None, :])
gs = np.array([j for j in itertools.product(range(-14, 15), repeat=3) if (j[0] + j[1] + j[2]) % 2 == 0], float) / (2 * s)  # Lambda* = (1/s) {k in (1/2)Z^3, sum in Z}
gs = gs[np.linalg.norm(gs, axis=1) < 6.0]
g0 = gs[np.linalg.norm(gs, axis=1) > 1e-12]
def Pm(v):
    n2 = (v * v).sum(-1)
    return v[..., :, None] * v[..., None, :] / n2[..., None, None], n2
P0, n20 = Pm(g0)
C0 = 4 * np.pi * (P0 * np.exp(-np.pi * n20)[:, None, None]).sum(0)
def D(q, reg=False):
    q = np.asarray(q, float)
    c = 1 - np.cos(2 * np.pi * pts @ q)
    Dm = (HF * c[:, None, None]).sum(0)
    v = q[None, :] + gs
    n2 = (v * v).sum(-1)
    ok = n2 > 1e-24
    if reg:
        ok &= np.linalg.norm(gs, axis=1) > 1e-12
    P, _ = Pm(v[ok])
    Dm += 4 * np.pi * (P * np.exp(-np.pi * n2[ok])[:, None, None]).sum(0)
    return Dm - C0
if __name__ == '__main__':
    H = np.array([1 / al, 0, 0]); N = np.array([0.5, 0.5, 0]) / al; Pp = np.array([0.5, 0.5, 0.5]) / al
    for name, q in (('H', H), ('N', N), ('P', Pp)):
        w = np.linalg.eigvalsh(D(q)); print(name, w, w.sum(), 4 * np.pi)
    # wedge scan qx>=qy>=qz>=0, qx+qy<=1/al
    best = (1e9, None); n = 60
    vals = []
    for i in range(n + 1):
        for j in range(i + 1):
            for k in range(j + 1):
                q = np.array([i, j, k]) / n / al
                if q[0] + q[1] > 1 / al + 1e-12 or i == 0:
                    continue
                lam = np.linalg.eigvalsh(D(q))[0]
                vals.append((lam / (q @ q), lam, tuple(np.round(q * al, 4))))
    vals.sort()
    print('min lambda/|q|^2 (q in units 1/a_l):', vals[:5])
    vals.sort(key=lambda t: t[1])
    print('min lambda:', vals[:5])
