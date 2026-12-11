"""Existence of an exact CC inside each verified symmetric Krawczyk box (for the corollary).
class 0 embedding: on the subspace v = 0, unknowns w = (x1..x5,u1..u3); equations: x-eqs of bodies 1..7 + gauge.
class 2 embedding: on the reflection-invariant subspace v_a0 = 0, u_p = u_q = s, v_p = h = -v_q;
   unknowns (x1..x5, u_a0, s, h); equations: x-eqs of line bodies 2..5, x-eq of a0, x-eq of p, y-eq of p, gauge.
The omitted equations hold identically on these subspaces (sum of x-forces; mirror symmetry), so a zero of the
reduced square system is an exact zero of the full system. Krawczyk (mpmath.iv) on a cube of radius r inside the
verified box gives existence; the solution therefore is THE unique zero of that box.
"""
import json, numpy as np
from mpmath import iv, mpf
iv.prec = 80

def F_full(q):
    n = 8
    cx = sum(p[0] for p in q) / 8; cy = sum(p[1] for p in q) / 8
    F = []
    for i in range(n):
        fx = q[i][0] - cx; fy = q[i][1] - cy
        for j in range(n):
            if j == i: continue
            dx = q[j][0] - q[i][0]; dy = q[j][1] - q[i][1]
            r2 = dx ** 2 + dy ** 2
            r3 = r2 * iv.sqrt(r2)
            fx += dx / r3; fy += dy / r3
        F += [fx, fy]
    return F

def make_sys(rec):
    P = rec['P']; z = rec['centre']; cls = rec['class']
    if cls == 0:
        def to_q(w):
            return [(w[k], iv.mpf(0)) for k in range(5)] + [(w[5 + a], iv.mpf(0)) for a in range(3)]
        def H(w):
            F = F_full(to_q(w))
            return [F[2 * i] for i in range(7)] + [sum(w[:8])]
        w0 = z[:8]
        return H, w0, lambda w: list(w[:8]) + [0.0, 0.0, 0.0]
    a0 = [a for a in range(3) if P[a] == a][0]; p, qq = [a for a in range(3) if P[a] != a]
    def to_q(w):
        u = [None] * 3; v = [None] * 3
        u[a0] = w[5]; v[a0] = iv.mpf(0); u[p] = w[6]; u[qq] = w[6]; v[p] = w[7]; v[qq] = -w[7]
        return [(w[k], iv.mpf(0)) for k in range(5)] + [(u[a], v[a]) for a in range(3)]
    def H(w):
        F = F_full(to_q(w))
        return [F[2 * i] for i in range(1, 5)] + [F[2 * (5 + a0)], F[2 * (5 + p)], F[2 * (5 + p) + 1],
                                                   sum(w[:5]) + w[5] + 2 * w[6]]
    w0 = z[:5] + [z[5 + a0], z[5 + p], z[8 + p]]
    def to_z(w):
        u = [0.0] * 3; v = [0.0] * 3
        u[a0] = w[5]; u[p] = w[6]; u[qq] = w[6]; v[p] = w[7]; v[qq] = -w[7]
        return list(w[:5]) + u + v
    return H, w0, to_z

class D:
    """forward-mode AD over mpmath intervals: value v (iv) and gradient g (list of iv)"""
    __slots__ = ('v', 'g')
    def __init__(self, v, g): self.v = v; self.g = g
    @staticmethod
    def lift(x, n):
        return x if isinstance(x, D) else D(iv.mpf(x) if not isinstance(x, type(iv.mpf(0))) else x, [iv.mpf(0)] * n)
    def __add__(a, b):
        b = D.lift(b, len(a.g)); return D(a.v + b.v, [x + y for x, y in zip(a.g, b.g)])
    __radd__ = __add__
    def __sub__(a, b):
        b = D.lift(b, len(a.g)); return D(a.v - b.v, [x - y for x, y in zip(a.g, b.g)])
    def __rsub__(a, b):
        b = D.lift(b, len(a.g)); return b - a
    def __neg__(a): return D(-a.v, [-x for x in a.g])
    def __mul__(a, b):
        b = D.lift(b, len(a.g)); return D(a.v * b.v, [a.v * y + b.v * x for x, y in zip(a.g, b.g)])
    __rmul__ = __mul__
    def __truediv__(a, b):
        b = D.lift(b, len(a.g)); q = a.v / b.v
        return D(q, [(x - q * y) / b.v for x, y in zip(a.g, b.g)])
    def __rtruediv__(a, b):
        b = D.lift(b, len(a.g)); return b / a
    def __pow__(a, k):
        assert k == 2
        return D(a.v ** 2, [2 * a.v * x for x in a.g])
def dsqrt(a):
    s = iv.sqrt(a.v); return D(s, [x / (2 * s) for x in a.g])

def F_full_ad(q):
    n = 8
    m = next(len(c.g) for p in q for c in p if isinstance(c, D))
    q = [(D.lift(p[0], m), D.lift(p[1], m)) for p in q]
    cx = sum((p[0] for p in q[1:]), q[0][0]) / 8; cy = sum((p[1] for p in q[1:]), q[0][1]) / 8
    F = []
    for i in range(n):
        fx = q[i][0] - cx; fy = q[i][1] - cy
        for j in range(n):
            if j == i: continue
            dx = q[j][0] - q[i][0]; dy = q[j][1] - q[i][1]
            r2 = dx ** 2 + dy ** 2
            r3 = r2 * dsqrt(r2)
            fx = fx + dx / r3; fy = fy + dy / r3
        F += [fx, fy]
    return F

def run_one(rec, r):
    global F_full
    H, w0, to_z = make_sys(rec)
    n = len(w0)
    # Newton refinement in double via AD point evaluation
    w = np.array(w0, float)
    def evalAD(W):
        X = [D(W[k], [iv.mpf(1) if j == k else iv.mpf(0) for j in range(n)]) for k in range(n)]
        return H(X)
    saved = F_full
    F_full = F_full_ad
    try:
        for _ in range(5):
            out = evalAD([iv.mpf(float(t)) for t in w])
            f = np.array([float(o.v.mid) for o in out]); J = np.array([[float(x.mid) for x in o.g] for o in out])
            w = w - np.linalg.solve(J, f)
        C = np.linalg.inv(J)
        W = [iv.mpf([float(w[k]) - r, float(w[k]) + r]) for k in range(n)]
        w0i = [iv.mpf(float(w[k])) for k in range(n)]
        Hc = [o.v for o in evalAD(w0i)]
        JW = [o.g for o in evalAD(W)]
    finally:
        F_full = saved
    K = []
    for i in range(n):
        s = w0i[i] - sum((iv.mpf(float(C[i, j])) * Hc[j] for j in range(n)), iv.mpf(0))
        for j in range(n):
            m = (1 if i == j else 0) - sum((iv.mpf(float(C[i, k])) * JW[k][j] for k in range(n)), iv.mpf(0))
            s += m * (W[j] - w0i[j])
        K.append(s)
    ok = all(K[k].a > W[k].a and K[k].b < W[k].b for k in range(n))
    # the full-space box [to_z(W)] must lie inside the verified box Z
    zlo = to_z([float(x.a) for x in W]); zhi = to_z([float(x.b) for x in W])
    # for class 2 the v_q coordinate is -h: swap ends where to_z negated
    lo = np.minimum(zlo, zhi); hi = np.maximum(zlo, zhi)
    inside = bool(np.all(lo >= np.array(rec['Zlo'])) and np.all(hi <= np.array(rec['Zhi'])))
    return ok, inside, w

if __name__ == '__main__':
    R = json.load(open('krawczyk_sym_report.json'))
    allok = True; out = []
    for rec in R:
        ok, ins, w = run_one(rec, 1e-6)
        allok &= ok and ins
        out.append({'idx': rec['idx'], 'class': rec['class'], 'exist_ok': bool(ok), 'inside_verified_box': ins})
        print(rec['idx'], rec['class'], 'existence', ok, 'inside', ins, flush=True)
    json.dump(out, open('exist_report.json', 'w'), indent=1)
    print('ALL OK:', allok)
