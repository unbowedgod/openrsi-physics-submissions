"""R1: Newton iterations (exact autograd Hessian) on all K radii+masses of a shell density.
usage: python newton.py start.(json|npy) out.json [iters]"""
import json, sys, time
import numpy as np
from autograd import value_and_grad, hessian
from opt import Bx, x_from, to_rm, load
from bfloat import B as Bfloat

src, out = sys.argv[1], sys.argv[2]
iters = int(sys.argv[3]) if len(sys.argv) > 3 else 5
r, m = load(src) if src.endswith(".json") else np.load(src).T
K = len(r)
x = x_from(r, m)
vg = value_and_grad(lambda x: Bx(x, K))
Hf = hessian(lambda x: Bx(x, K))
v, g = vg(x)
print("start %.13f" % v, flush=True)
for it in range(iters):
    t0 = time.time()
    Hm = Hf(x); Hm = (Hm + Hm.T) / 2
    lam, U = np.linalg.eigh(Hm)
    gu = U.T @ g
    # ascent: use only directions of negative curvature (maximisation), cap step by eigen floor
    floor = 1e-12 * np.max(np.abs(lam))
    step = np.where(lam < -floor, -gu / np.minimum(lam, -floor), 0.0)
    d = U @ step
    print(" it", it, "eig range %.3e %.3e  #pos %d  |g| %.3e  pred gain %.3e  (%.0fs)" %
          (lam.min(), lam.max(), np.sum(lam > floor), np.linalg.norm(g), 0.5 * gu @ step, time.time() - t0), flush=True)
    a = 1.0
    while a > 1e-4:
        v2, g2 = vg(x + a * d)
        if v2 > v:
            break
        a /= 2
    if v2 <= v:
        print(" no ascent"); break
    x, v, g = x + a * d, v2, g2
    rr, mm = to_rm(x, K)
    print(" it", it, "alpha", a, "B=%.13f" % v, "float %.13f" % Bfloat(rr, mm), flush=True)

# write integer ticks (1e-12): rounded radii, masses rounded on the cumulative scale (sum exactly 2*10^12)
T = 10**12
rr, mm = to_rm(x, K)
Rt = np.rint(rr * T).astype(np.int64); Rt[-1] = T
Mc = np.rint(np.concatenate([[0], np.cumsum(mm) / np.sum(mm) * 2]) * T).astype(np.int64); Mc[-1] = 2 * T
assert np.all(np.diff(Rt) > 0) and np.all(np.diff(Mc) >= 0)
json.dump({"shells": [[int(a), int(b)] for a, b in zip(Rt, np.diff(Mc))]}, open(out, "w"), separators=(",", ":"))
print("wrote", out)
