"""Krawczyk uniqueness boxes (mpmath.iv, outward-rounded, 80-bit) around the known solutions of the
5-on-a-line system that have an off-line body ON the line (embeddings of class 0 = collinear CC and of
class 2 = the CC with 6 collinear bodies).

System in z = (x1..x5, u1..u3, v1..v3) (11 unknowns):
  G_1..G_16 : the 16 CC equations F_i = sum_j (q_j-q_i)/r^3 + (q_i - c), c = mean(q) (no gauge used)
  G_17      : x1+..+x5+u1+u2+u3 = 0  (translation gauge c_x = 0)
A square subsystem H (11 rows, chosen by pivoted QR at the solution) is used. If K(Z) is inside int(Z),
H has exactly one zero in Z, hence the full system has at most one zero in Z: the embedded CC itself.
"""
import numpy as np, sys, json
import mpmath
from mpmath import iv, mp
from scipy.linalg import qr

iv.prec = 80
mp.prec = 80

def body_pos(z):
    return [(z[k], 0) for k in range(5)] + [(z[5 + a], z[8 + a]) for a in range(3)]

def dq_dz():
    # q (16) as linear function of z (11): constant matrix
    M = np.zeros((16, 11))
    for k in range(5): M[2 * k, k] = 1
    for a in range(3):
        M[2 * (5 + a), 5 + a] = 1; M[2 * (5 + a) + 1, 8 + a] = 1
    return M
MQ = dq_dz()

def G_float(z):
    q = np.array(body_pos(z), float)
    D = q[None] - q[:, None]; r2 = (D ** 2).sum(-1); np.fill_diagonal(r2, 1)
    inv3 = r2 ** -1.5; np.fill_diagonal(inv3, 0)
    F = (D * inv3[..., None]).sum(1) + (q - q.mean(0))
    return np.concatenate([F.ravel(), [z[:8].sum()]])

def J_float(z):
    q = np.array(body_pos(z), float); n = 8
    Jq = np.zeros((16, 16))
    for i in range(n):
        for j in range(n):
            if i == j: continue
            d = q[j] - q[i]; r2 = d @ d
            K = np.eye(2) / r2 ** 1.5 - 3 * np.outer(d, d) / r2 ** 2.5
            Jq[2 * i:2 * i + 2, 2 * j:2 * j + 2] += K
            Jq[2 * i:2 * i + 2, 2 * i:2 * i + 2] -= K
        for j in range(n):
            Jq[2 * i:2 * i + 2, 2 * j:2 * j + 2] += ((1.0 if i == j else 0.0) - 1.0 / n) * np.eye(2)
    J = Jq @ MQ
    return np.vstack([J, np.r_[np.ones(8), np.zeros(3)][None]])

def newton_refine(z, it=8):
    z = np.array(z, float)
    for _ in range(it):
        z = z - np.linalg.lstsq(J_float(z), G_float(z), rcond=None)[0]
    return z

def iv_vec_G_J(Z, rows):
    """interval enclosures of G (selected rows) at point/box Z (list of iv) and of J over Z"""
    q = [(Z[k], iv.mpf(0)) for k in range(5)] + [(Z[5 + a], Z[8 + a]) for a in range(3)]
    n = 8
    cx = sum(p[0] for p in q) / 8; cy = sum(p[1] for p in q) / 8
    F = []
    Jq = [[iv.mpf(0) for _ in range(16)] for _ in range(16)]
    for i in range(n):
        fx = q[i][0] - cx; fy = q[i][1] - cy
        for j in range(n):
            if i == j: continue
            dx = q[j][0] - q[i][0]; dy = q[j][1] - q[i][1]
            r2 = dx * dx + dy * dy
            r = iv.sqrt(r2); r3 = r2 * r; r5 = r3 * r2
            fx += dx / r3; fy += dy / r3
            kxx = 1 / r3 - 3 * dx * dx / r5; kyy = 1 / r3 - 3 * dy * dy / r5; kxy = -3 * dx * dy / r5
            for (a, b, val) in ((0, 0, kxx), (0, 1, kxy), (1, 0, kxy), (1, 1, kyy)):
                Jq[2 * i + a][2 * j + b] += val
                Jq[2 * i + a][2 * i + b] -= val
        for j in range(n):
            w = (1 if i == j else 0) - mpmath.mpf(1) / 8
            Jq[2 * i][2 * j] += w; Jq[2 * i + 1][2 * j + 1] += w
        F += [fx, fy]
    F.append(sum(Z[:8]))
    # J = Jq @ MQ, plus gauge row
    J = []
    for r_ in range(16):
        J.append([sum((Jq[r_][c_] for c_ in range(16) if MQ[c_, k] != 0), iv.mpf(0)) for k in range(11)])
    J.append([iv.mpf(1)] * 8 + [iv.mpf(0)] * 3)
    return [F[r_] for r_ in rows], [J[r_] for r_ in rows]

def krawczyk(zs, rho, rows, Cmat):
    n = 11
    Zlo = [float(zs[k] - rho) for k in range(n)]; Zhi = [float(zs[k] + rho) for k in range(n)]
    Z = [iv.mpf([Zlo[k], Zhi[k]]) for k in range(n)]
    z0 = [iv.mpf(float(zs[k])) for k in range(n)]
    H0, _ = iv_vec_G_J(z0, rows)
    _, JZ = iv_vec_G_J(Z, rows)
    C = [[iv.mpf(float(Cmat[i, j])) for j in range(n)] for i in range(n)]
    K = []
    for i in range(n):
        s = z0[i] - sum((C[i][j] * H0[j] for j in range(n)), iv.mpf(0))
        for j in range(n):
            m_ij = (1 if i == j else 0) - sum((C[i][k] * JZ[k][j] for k in range(n)), iv.mpf(0))
            s += m_ij * (Z[j] - z0[j])
        K.append(s)
    ok = all((K[k].a > Z[k].a) and (K[k].b < Z[k].b) for k in range(n))
    return ok, (Zlo, Zhi), K

def main():
    E = np.load('embeddings.npy'); cls = np.load('embeddings_cls.npy')
    out = []; report = []
    for e, z in enumerate(E):
        zs = newton_refine(z)
        J = J_float(zs)
        _, _, piv = qr(J.T, pivoting=True)
        rows = sorted(piv[:11].tolist())
        Js = J[rows]
        cond = np.linalg.cond(Js)
        Cmat = np.linalg.inv(Js)
        best = None
        for rho in (0.05, 0.03, 0.02, 0.01, 0.005, 0.002, 0.001, 3e-4, 1e-4):
            ok, (Zlo, Zhi), K = krawczyk(zs, rho, rows, Cmat)
            if ok:
                best = (rho, Zlo, Zhi); break
        report.append({'idx': e, 'class': int(cls[e]), 'rho': None if best is None else best[0], 'cond': float(cond),
                       'resid': float(np.abs(G_float(zs)).max()), 'z': zs.tolist(), 'rows': rows})
        print(e, int(cls[e]), 'rho', None if best is None else best[0], f'cond {cond:.1f}', flush=True)
        if best is not None:
            out.append(np.stack([best[1], best[2]], -1))
    np.save('kboxes.npy', np.array(out))
    json.dump(report, open('krawczyk_report.json', 'w'), indent=1)
    print('verified', len(out), 'of', len(E))

if __name__ == '__main__':
    main()
