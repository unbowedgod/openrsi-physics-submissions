"""Float-only probe (no proof burden): GHS secant for an R + k-exponential-tail minorant, numba kernel + Krylov-Schur (ks.py).
usage: python fastprobe.py R beta1,beta2,.. c1,c2,... [s0=5e-5] [P1,P2,..]  (env NT threads, DT delta target, TOL, NCV)
a_i from the LP in design.design; u = cap*(1-1e-7); prints the raw secant log(l1/l0)/s0 and gaps. Float only."""
import os, sys, math, json, time
NT = int(os.environ.get('NT', '6'))
os.environ['NUMBA_NUM_THREADS'] = str(NT); os.environ['OPENBLAS_NUM_THREADS'] = str(NT)
import numpy as np, numba as nb
from kern2 import apply_k2
from math import comb, factorial

@nb.njit(parallel=True, cache=False)
def apply_k(v, wp, wm, mats, dims, R, out):
    # v,out: (N, T); mats: (4, k, Dmax, Dmax) index 2*d+(e==+1)
    N, T = v.shape; HALF = N // 2; k = dims.shape[0]
    nth = nb.get_num_threads(); per = (N + nth - 1) // nth
    for th in nb.prange(nth):
        a = np.empty(T); b = np.empty(T)
        for s in range(th * per, min(N, (th + 1) * per)):
            d = s // HALF; f = s - d * HALF
            for ei in range(2):
                src = 2 * f + ei
                for x in range(T): a[x] = v[src, x]
                post = T
                pre = 1
                for ax in range(k):
                    D = dims[ax]; post = post // D
                    M = mats[2 * d + ei, ax]
                    for p in range(pre):
                        for i in range(D):
                            bo = (p * D + i) * post
                            for x in range(post): b[bo + x] = 0.0
                            for j in range(D):
                                c = M[i, j]
                                if c != 0.0:
                                    bi = (p * D + j) * post
                                    for x in range(post): b[bo + x] += c * a[bi + x]
                    pre = pre * D
                    a, b = b, a
                w = wp[s] if ei == 1 else wm[s]
                if ei == 0:
                    for x in range(T): out[s, x] = w * a[x]
                else:
                    for x in range(T): out[s, x] += w * a[x]

def tail_mat(q, A, b, P, d, e):
    n = P + 1; shift = (1 - q) * d; slope = 4 * b if e == 1 else 0.0
    M = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            M[i, j] = factorial(i) / factorial(j) * A ** (j - i) * sum(
                comb(j, kk) * q ** kk * shift ** (j - kk) * slope ** (i - kk) / factorial(i - kk) for kk in range(min(i, j) + 1))
    return M

class Model:
    def __init__(self, R, beta, tails):  # tails: list of (q, a, P)
        self.R = R; self.beta = beta; N = 1 << R; self.N = N
        self.t = []
        for q, a, P in tails:
            b = beta * a / (1 - q); A = 4 * b / (1 - q)
            self.t.append((q, a, P, b, A, A ** (P + 1) / factorial(P + 1) / (1 - A / (P + 2))))
        self.dims = np.array([P + 1 for q, a, P in tails], dtype=np.int64); Dm = int(self.dims.max())
        self.T = int(np.prod(self.dims)); self.CB = max(1, min(16, N // (4 * NT)))
        self.mats = np.zeros((4, len(tails), Dm, Dm))
        for ti, (q, a, P, b, A, dl) in enumerate(self.t):
            for d in (0, 1):
                for ei, e in ((0, -1), (1, 1)):
                    self.mats[2 * d + ei, ti, :P + 1, :P + 1] = tail_mat(q, A, b, P, d, e)
        self.HR = sum(1 / r ** 2 for r in range(1, R + 1))
        self.missing = math.pi ** 2 / 6 - self.HR - sum(a / (1 - q) for q, a, P, *_ in self.t)
        self.delta = sum(x[5] for x in self.t); self.BSUM = sum(x[3] for x in self.t)
        st = np.arange(N, dtype=np.int64); self.bitsum = np.zeros(N)
        for r in range(1, R + 1): self.bitsum += 2 * beta / r ** 2 * ((st >> (r - 1)) & 1)
        self.old = ((st >> (R - 1)) & 1).astype(float)
    def weights(self, h):
        b, B = self.bitsum, self.BSUM
        return np.exp(b - 2 * self.beta * self.HR + h - B - 2 * B * self.old), np.exp(-b - h + B - 2 * B * self.old)
    def op(self, h):
        wp, wm = self.weights(h); out = np.empty((self.N, self.T))
        def mv(x):
            apply_k2(x.reshape(self.N, self.T), wp, wm, self.mats, self.dims, out, self.CB)
            return out.ravel().copy()
        return mv
    def perron(self, h, v0=None, tol=1e-12, ncv=14):
        from ks import perron_ks
        n = self.N * self.T; mv = self.op(h)
        lam, v, cnt = perron_ks(mv, n, v0, tol=tol, m=ncv, p=5, log=(lambda *a: print('ks', *a, flush=True)) if os.environ.get('KSLOG') else None)
        o = mv(v); m = v > 1e-200; r = o[m] / v[m]
        return lam, v, cnt, (float(r.min()), float(r.max()))

def secant(R, beta, tails, s0=5e-5, u=None, v0=None, tol=1e-12, ncv=8):
    M = Model(R, beta, tails); cap = 1 / math.sqrt(2 * beta); u = cap * (1 - 1e-7) if u is None else u
    H = 2 * beta * u * M.missing
    l0, v, c0, w0 = M.perron(H, v0, tol, ncv); l1, v, c1, w1 = M.perron(H + s0, v, tol, ncv)
    sec = math.log(l1 / l0 / (1 - M.delta)) / s0; raw = math.log(l1 / l0) / s0
    return dict(R=R, beta=beta, dims=M.dims.tolist(), missing=M.missing, delta=M.delta, A=[round(x[4], 3) for x in M.t],
                secant=sec, raw=raw, cap=cap, gap=cap - sec, gapraw=cap - raw, mv=[c0, c1], coll=[w0, w1], l=[l0, l1]), v

if __name__ == '__main__':
    from design import design
    R = int(sys.argv[1]); betas = [float(x) for x in sys.argv[2].split(',')]; cs = [float(x) for x in sys.argv[3].split(',')]
    s0 = float(sys.argv[4]) if len(sys.argv) > 4 else 5e-5
    v = None
    for beta in betas:
        a, mis, A, P = design(R, cs, beta, float(os.environ.get('DT', '2e-10')))
        if len(sys.argv) > 5: P = [int(x) for x in sys.argv[5].split(',')]
        t0 = time.time()
        res, v = secant(R, beta, [(math.exp(-c), ai, p) for c, ai, p in zip(cs, a, P)], s0, v0=v, tol=float(os.environ.get('TOL','1e-11')), ncv=int(os.environ.get('NCV', str(max(6, min(14, int(2.6e9 / (8 * (1 << R) * np.prod([p + 1 for p in P]))) - 1))))))
        res['c'] = cs; res['secs'] = round(time.time() - t0, 1)
        print(json.dumps(res), flush=True)
