"""R2 red team: independent, NON-rigorous re-derivation of the Moth I KAM data.

Independent of kam3b.py/prove.py in every component:
  * integrator: scipy DOP853 (float64), full planar 3-body problem in inertial Cartesian coordinates;
  * section: Newton projection onto cross(r1-r3, r2-r3) = 0 by time-rescaled integration;
  * fixed point: Newton with finite-difference Jacobian, started from Hristov et al.'s initial condition;
  * 3-jet: least-squares polynomial fit (degree 6) of the return map on a cloud of points;
  * normal form: closed formula for the resonant cubic terms, cubic(G o phi) = C3 + DQ . h2.
Usage: python -I r2_float.py [H] [K]
"""
import sys, json, itertools
import numpy as np
from scipy.integrate import solve_ivp

H = float(sys.argv[1]) if len(sys.argv) > 1 else 2e-3
KPTS = int(sys.argv[2]) if len(sys.argv) > 2 else 700
RT, AT = 1e-13, 1e-15
# Moth I, Hristov-Hristova-Tanikawa catalogue entry #2 (https://db2.fmi.uni-sofia.bg/3bodystab971/), 40 digits
vx = float('0.4644451728180666818221407827174957590921')
vy = float('0.3960600146528147819278081482379949101131')
E = 3 * (vx * vx + vy * vy) - 2.5
T0 = 14.894305175042124


def rhs(t, y, K, scale=None):
    Y = y.reshape(12, K)
    r = [Y[0:2], Y[2:4], Y[4:6]]
    acc = [np.zeros((2, K)) for _ in range(3)]
    for i, j in ((0, 1), (0, 2), (1, 2)):
        d = r[j] - r[i]
        f = d / ((d * d).sum(0) ** 1.5)
        acc[i] += f
        acc[j] -= f
    out = np.vstack([Y[6:12], acc[0], acc[1], acc[2]])
    if scale is not None:
        out = out * scale[None, :]
    return out.ravel()


def to_cart(z):
    """z = (q1, q2, p1, p2) on the section q3 = 0, middle body 2, dq3/dt > 0; frame e1 = (1, 0)."""
    q1, q2, p1, p2 = z
    u = q2 / q1
    V = 1 / q1 + 1 / abs(q2) + 1 / abs(q2 - q1)
    p3 = np.sqrt((E + V - (p1 * p1 + p2 * p2 + p1 * p2)) / (1 + u * u - u))
    x, y = np.array([q1, 0.0]), np.array([q2, 0.0])
    Px, Py = np.array([p1, -u * p3]), np.array([p2, p3])
    ra = -(x + y) / 3
    r1, r2, r3 = ra + x, ra + y, ra           # b = body 1, c = body 2, a = body 3
    v1, v2, v3 = Px, Py, -Px - Py
    return np.concatenate([r1, r2, r3, v1, v2, v3])


def gfun(Y):
    x, y = Y[0:2] - Y[4:6], Y[2:4] - Y[4:6]
    xd, yd = Y[6:8] - Y[10:12], Y[8:10] - Y[10:12]
    g = x[0] * y[1] - x[1] * y[0]
    gd = xd[0] * y[1] - xd[1] * y[0] + x[0] * yd[1] - x[1] * yd[0]
    return g, gd


def reduce_(Y):
    x, y = Y[0:2] - Y[4:6], Y[2:4] - Y[4:6]
    q1 = np.sqrt((x * x).sum(0))
    e1 = x / q1
    return np.vstack([q1, (y * e1).sum(0), (Y[6:8] * e1).sum(0), (Y[8:10] * e1).sum(0)]), x, y


def retmap(Z):
    """Z: (4, K) section points -> images (4, K) after one period (16 syzygies)."""
    K = Z.shape[1]
    Y0 = np.stack([to_cart(Z[:, k]) for k in range(K)], axis=1)
    sol = solve_ivp(rhs, (0, T0), Y0.ravel(), method='DOP853', rtol=RT, atol=AT, args=(K,))
    Y = sol.y[:, -1].reshape(12, K)
    for _ in range(4):
        g, gd = gfun(Y)
        dt = -g / gd
        s = solve_ivp(rhs, (0, 1), Y.ravel(), method='DOP853', rtol=RT, atol=AT, args=(K, dt))
        Y = s.y[:, -1].reshape(12, K)
    g, gd = gfun(Y)
    red, x, y = reduce_(Y)
    xy, xx = (x * y).sum(0), (x * x).sum(0)
    assert np.all(gd > 0) and np.all((xy > 0) & (xy < xx)), 'not back on the start chart (2, +)'
    return red, np.abs(g).max(), sol.t.size


# ---------------------------------------------------------------- fixed point
z = np.array([2.0, 1.0, -vx, 2 * vx])
hfd = 1e-6
for it in range(5):
    pts = [z] + [z + s * hfd * np.eye(4)[b] for b in range(4) for s in (1, -1)]
    img, gres, nst = retmap(np.array(pts).T)
    F = img[:, 0] - z
    J = np.array([(img[:, 1 + 2 * b] - img[:, 2 + 2 * b]) / (2 * hfd) for b in range(4)]).T
    z = z - np.linalg.solve(J - np.eye(4), F)
    print('Newton %d |F| = %.3e  steps %d  |g| %.1e' % (it, np.abs(F).max(), nst, gres), flush=True)
    if np.abs(F).max() < 1e-13:
        break
print('fixed point', repr(z))

# ---------------------------------------------------------------- 3-jet by polynomial fit
DEG = 6
mons = [m for d in range(DEG + 1) for m in itertools.product(range(d + 1), repeat=4) if sum(m) == d]
rng = np.random.default_rng(1)
U = rng.uniform(-1, 1, (4, KPTS))
U[:, 0] = 0
img, gres, nst = retmap(z[:, None] + H * U)
print('cloud: %d points, h = %.1e, steps %d, |g| %.1e' % (KPTS, H, nst, gres), flush=True)
V = np.array([np.prod([U[i] ** m[i] for i in range(4)], axis=0) for m in mons]).T
coef, res, rk, sv = np.linalg.lstsq(V, (img - z[:, None]).T, rcond=None)
fitres = np.abs(V @ coef - (img - z[:, None]).T).max()
print('fit: rank %d/%d, cond %.1e, max residual %.2e, constant term %.2e' % (
    rk, len(mons), sv[0] / sv[-1], fitres, np.abs(coef[0]).max()), flush=True)
jet = {}
for k, m in enumerate(mons):
    if 1 <= sum(m) <= 3:
        jet[m] = coef[k] / H ** sum(m)            # vector of the 4 components
A = np.array([jet[tuple(1 if t == b else 0 for t in range(4))] for b in range(4)]).T

# ---------------------------------------------------------------- linear data
Jm = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])
print('DP =\n', A)
print('symplectic defect %.2e' % np.abs(A.T @ Jm @ A - Jm).max())
ev, W = np.linalg.eig(A)
up = [i for i in range(4) if ev[i].imag > 0]
up.sort(key=lambda i: np.angle(ev[i]), reverse=True)        # nu1 ~ 0.49 first, as in prove.py
lam = np.array([ev[up[0]], ev[up[1]], ev[up[0]].conjugate(), ev[up[1]].conjugate()])
nu = np.angle(lam[:2]) / (2 * np.pi)
print('|lambda| - 1:', np.abs(lam[:2]) - 1, ' nu =', nu)
C = np.stack([W[:, up[0]], W[:, up[1]], W[:, up[0]].conj(), W[:, up[1]].conj()], axis=1)
Ci = np.linalg.inv(C)
worst = min((abs(k1 * nu[0] + k2 * nu[1] - round(k1 * nu[0] + k2 * nu[1])), k1, k2)
            for k1 in range(-4, 5) for k2 in range(-4, 5) if 0 < abs(k1) + abs(k2) <= 4)
print('min |k.nu - n| over |k| <= 4: %.6f at %s' % (worst[0], worst[1:]))

# ---------------------------------------------------------------- normal form (dict polynomials)
def pmul(p, q, N=3):
    r = {}
    for a, x in p.items():
        for b, y in q.items():
            m = tuple(i + j for i, j in zip(a, b))
            if sum(m) <= N:
                r[m] = r.get(m, 0) + x * y
    return r


def padd(p, q, c=1):
    r = dict(p)
    for m, x in q.items():
        r[m] = r.get(m, 0) + c * x
    return r


e = [tuple(1 if t == b else 0 for t in range(4)) for b in range(4)]
Lw = [{e[c]: C[b, c] for c in range(4)} for b in range(4)]        # z_b = sum_c C[b,c] w_c
TCw = [dict() for _ in range(4)]
for m in jet:
    p = {(0, 0, 0, 0): 1.0}
    for b in range(4):
        for _ in range(m[b]):
            p = pmul(p, Lw[b])
    for a in range(4):
        TCw[a] = padd(TCw[a], p, jet[m][a])
G = [dict() for _ in range(4)]
for a in range(4):
    for b in range(4):
        G[a] = padd(G[a], TCw[b], Ci[a, b])
offd = max(abs(G[a].get(e[b], 0)) for a in range(4) for b in range(4) if a != b)
print('off-diagonal linear part in eigenbasis %.1e' % offd)
Q = [{m: c for m, c in G[j].items() if sum(m) == 2} for j in range(4)]
C3 = [{m: c for m, c in G[j].items() if sum(m) == 3} for j in range(4)]
h2 = [{m: c / (np.prod(lam ** np.array(m)) - lam[j]) for m, c in Q[j].items()} for j in range(4)]


def deriv(p, k):
    return {tuple(x - (1 if t == k else 0) for t, x in enumerate(m)): c * m[k] for m, c in p.items() if m[k] > 0}


cub = []
for j in range(4):
    acc = dict(C3[j])
    for k in range(4):
        acc = padd(acc, pmul(deriv(Q[j], k), h2[k]))
    cub.append(acc)
res = {(0, 0): (2, 0, 1, 0), (0, 1): (1, 1, 0, 1), (1, 0): (1, 1, 1, 0), (1, 1): (0, 2, 0, 1)}
d = {k: cub[k[0]].get(mon, 0) / lam[k[0]] for k, mon in res.items()}
for k in sorted(d):
    print('d%d%d = %s' % (k[0] + 1, k[1] + 1, d[k]))
tau = np.array([[d[(0, 0)].imag, d[(0, 1)].imag], [d[(1, 0)].imag, d[(1, 1)].imag]])
kap = [np.imag(C[:, l] @ Jm @ C[:, l].conj()) for l in range(2)]
taun = tau / np.array(kap)[None, :]
print('normalised twist tau_jl/kappa_l =\n', taun)
print('normalised det = %.10e   Krein signs %s' % (np.linalg.det(taun), ['+' if k > 0 else '-' for k in kap]))
json.dump(dict(H=H, K=KPTS, fixed_point=list(z), nu=list(nu), DP=A.tolist(), taun=taun.tolist(),
               detn=float(np.linalg.det(taun)), re_d=[float(d[k].real) for k in sorted(d)], fitres=float(fitres)),
          open('r2_float_H%.0e.json' % H, 'w'), indent=1)
