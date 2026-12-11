"""Threshold optimiser for comb3 (0,1) codes with CombKernel.
usage: opt_comb.py kind M K q0 rounds init.npz|"" tag [maxiter]"""
import sys, time, numpy as np
from scipy.optimize import minimize, brentq
from symfast import FastKernel
from combkern import CombKernel
from symcap import channel_params

kind, M, K, q = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
rounds = int(sys.argv[5]); init = sys.argv[6]; tag = sys.argv[7]
maxiter = int(sys.argv[8]) if len(sys.argv) > 8 else 300
m, res = 3, [0, 1]
kidx = [np.arange(r, K + 1, m) for r in res]
sizes = [len(x) for x in kidx]
k = np.arange(K + 1)
if init:
    d = np.load(init)
    v = [np.pad(d[f"v{i}"], (0, max(0, K + 1 - len(d[f"v{i}"]))))[: K + 1] for i in range(2)]
else:
    env = np.exp(-(k - K / 4) ** 2 / (4 * (K / 7) ** 2)); v = [env, env]
x = np.concatenate([v[i][kidx[i]] for i in range(2)])

def split(x):
    return [x[: sizes[0]], x[sizes[0]:]]

def ck_at(qq):
    r, s = channel_params(kind, qq)
    return CombKernel(FastKernel(M, r, s, K), m, res)

def icq(qq, x):
    return ck_at(qq).value_grad(split(x / np.linalg.norm(x)), need_grad=False)[0]

import os
best = float(np.load(f"../runs/{tag}.npz")["thr"]) if os.path.exists(f"../runs/{tag}.npz") else -1
for rd in range(rounds):
    t0 = time.time(); ck = ck_at(q)
    def f(x):
        nrm = np.linalg.norm(x); y = x / nrm
        ic, gs = ck.value_grad(split(y))
        g = np.concatenate(gs)
        return -ic, -(g - y * (y @ g)) / nrm
    x_prev = x.copy()
    r = minimize(f, x, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "gtol": 1e-13, "ftol": 1e-16})
    x = r.x / np.linalg.norm(r.x); ic = -r.fun
    if ic <= 1e-13:
        print(f"[{tag}] rd {rd} q={q:.6f} collapsed", flush=True); x = x_prev; q -= 0.0008; continue
    try:
        i1 = icq(q + 4e-4, x)
        qs = q + 4e-4 * ic / (ic - i1)            # secant guess
        lo, hi = qs - 2e-4, qs + 2e-4
        while icq(lo, x) < 0: lo -= 2e-4
        while icq(hi, x) > 0: hi += 2e-4
        qt = brentq(lambda qq: icq(qq, x), lo, hi, xtol=1e-9)
    except Exception as e:
        qt = float("nan")
    v = [np.zeros(K + 1), np.zeros(K + 1)]
    for i in range(2): v[i][kidx[i]] = split(x)[i]
    nbar = sum((k * vv * vv).sum() for vv in v)
    print(f"[{tag}] rd {rd} q={q:.6f} Ic={ic:.3e} nit={r.nit} thr={qt:.7f} nbar={nbar:.2f} tail={sum((vv[-6:]**2).sum() for vv in v):.1e} {time.time()-t0:.0f}s", flush=True)
    if np.isfinite(qt) and qt > best:
        best = qt; np.savez(f"../runs/{tag}.npz", v0=v[0], v1=v[1], q=q, thr=qt, M=M)
    if np.isfinite(qt): np.savez(f"../runs/{tag}_last.npz", v0=v[0], v1=v[1], q=q, thr=qt, M=M)  # resume point
    if np.isfinite(qt):
        q = qt - 0.0002
