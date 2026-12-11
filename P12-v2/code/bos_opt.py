"""Optimise comb codes for the emergent bosonic channel (design aid only).
usage: bos_opt.py kind Din mod r0,r1 q0 rounds [init.npz] [center]"""
import sys, time, numpy as np
from scipy.optimize import minimize, brentq
from bos import BosChannel, ic_grad, gauss_params

kind, Din, mod, res, q = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), [int(x) for x in sys.argv[4].split(",")], float(sys.argv[5])
rounds = int(sys.argv[6]); init = sys.argv[7] if len(sys.argv) > 7 and sys.argv[7] else None
center = float(sys.argv[8]) if len(sys.argv) > 8 else Din / 2.5
k = np.arange(Din)
masks = [(k % mod) == r for r in res]
if init:
    d = np.load(init); x = np.concatenate([np.pad(d[f"v{i}"], (0, max(0, Din - len(d[f"v{i}"]))))[:Din][m] for i, m in enumerate(masks)])
else:
    env = np.exp(-(k - center) ** 2 / (4 * (Din / 6) ** 2))
    x = np.concatenate([env[m] for m in masks])

def chan(qq):
    T, G = gauss_params(kind, qq)
    return BosChannel(T, G, Din, int(Din * G + 8 * np.sqrt(Din * G) + 40))

def unpack(x):
    out, o = [], 0
    for m in masks:
        v = np.zeros(Din); v[m] = x[o:o + m.sum()]; o += m.sum(); out.append(v)
    return out

def icq(qq, vs):
    return ic_grad(chan(qq), vs, False)[0]

tag = f"bos_{kind}_D{Din}_m{mod}_{'_'.join(map(str,res))}"
best = -1
for rd in range(rounds):
    t0 = time.time(); ch = chan(q)
    def f(x):
        nrm = np.linalg.norm(x); y = x / nrm; vs = unpack(y)
        ic, gs = ic_grad(ch, vs)
        gv = np.concatenate([g[m] for g, m in zip(gs, masks)])
        return -ic, -(gv - y * (y @ gv)) / nrm
    x_prev = x.copy()
    r = minimize(f, x, jac=True, method="L-BFGS-B", options={"maxiter": 600, "gtol": 1e-13, "ftol": 1e-16})
    x = r.x / np.linalg.norm(r.x); vs = unpack(x); ic = -r.fun
    if ic <= 1e-13:
        print(f"[{tag}] rd {rd} q={q:.6f} collapsed", flush=True); x = x_prev; q -= 0.001; continue
    try:
        hi = q + 0.002
        while icq(hi, vs) > 0: hi += 0.002
        qt = brentq(lambda qq: icq(qq, vs), q, hi, xtol=1e-9)
    except Exception:
        qt = float("nan")
    nbar = sum((k * v * v).sum() for v in vs)
    print(f"[{tag}] rd {rd} q={q:.6f} Ic={ic:.3e} nit={r.nit} thr={qt:.7f} nbar={nbar:.2f} tail={sum((v[-10:]**2).sum() for v in vs):.1e} {time.time()-t0:.0f}s", flush=True)
    if np.isfinite(qt) and qt > best:
        best = qt; np.savez(f"../runs/{tag}.npz", v0=vs[0], v1=vs[1], q=q, thr=qt)
    if np.isfinite(qt):
        q = qt - 0.0002
