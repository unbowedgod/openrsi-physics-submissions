"""GPU DMRG polish at fixed max bond dimension (torch).  FP32 Lanczos, FP64 environments + FP64 accept test.

usage: gpu_dmrg.py in.npz clifford.txt out.npz --sweeps N --mode 1s|2s [--dmax 1024] [--envdir DIR]
Every accepted local update lowers the FP64 Rayleigh quotient, so the stored MPS energy is monotone
(up to FP64 rounding).  Final energy must still be re-checked with eval_energy.py (CPU, independent path).
"""
import argparse, os, time, json, numpy as np, torch, p21

ap = argparse.ArgumentParser()
ap.add_argument("inp"); ap.add_argument("cliff"); ap.add_argument("out")
ap.add_argument("--sweeps", type=int, default=1); ap.add_argument("--mode", default="1s")
ap.add_argument("--dmax", type=int, default=1024); ap.add_argument("--envdir", default="envs")
ap.add_argument("--lanczos", type=int, default=10); ap.add_argument("--log", default="sweeps.jsonl")
ap.add_argument("--E0", type=float, default=-298.4)  # energy shift (keeps envs O(1))
args = ap.parse_args()
torch.backends.cuda.matmul.allow_tf32 = False
dev = "cuda"; f64, f32 = torch.float64, torch.float32
os.makedirs(args.envdir, exist_ok=True)
N = p21.N

order, A = p21.load_mps(args.inp)
gates = p21.read_gates(args.cliff)
W, wmax, _ = p21.build_mpo(p21.hamiltonian_strings(gates), order)


def T(x, dt=f64): return torch.as_tensor(x, dtype=dt, device=dev)


def lstep(Lv, a, w):
    t = torch.tensordot(Lv, a, ([2], [0]))
    t = torch.tensordot(t, w, ([1, 2], [0, 2]))
    t = torch.tensordot(a, t, ([0, 1], [0, 2]))
    return t.permute(0, 2, 1).contiguous()


def rstep(Rv, a, w):
    t = torch.tensordot(a, Rv, ([2], [2]))
    t = torch.tensordot(t, w, ([1, 3], [2, 3]))
    t = torch.tensordot(a, t, ([1, 2], [3, 1]))
    return t.permute(0, 2, 1).contiguous()


def hx1(Lv, w, Rv, x):          # x (a,s,b)
    t = torch.tensordot(Lv, x, ([2], [0]))           # a' w s b
    t = torch.tensordot(t, w, ([1, 2], [0, 2]))       # a' b s' w'
    return torch.tensordot(t, Rv, ([1, 3], [2, 1]))   # a' s' b'


def hx2(Lv, w1, w2, Rv, x):     # x (a,s1,s2,b)
    t = torch.tensordot(Lv, x, ([2], [0]))           # a' w s1 s2 b
    t = torch.tensordot(t, w1, ([1, 2], [0, 2]))      # a' s2 b s1' w1
    t = torch.tensordot(t, w2, ([4, 1], [0, 2]))      # a' b s1' s2' w2
    return torch.tensordot(t, Rv, ([1, 4], [2, 1]))   # a' s1' s2' b'


def lanczos(mv, x0, k):
    """Ground vector of mv in span Krylov(x0,k), FP32. returns (vec, eig)."""
    V = []; al = []; be = []
    v = x0 / x0.norm(); V.append(v)
    for j in range(k):
        w = mv(v)
        a = torch.dot(w.flatten(), v.flatten()); al.append(a.item())
        w = w - a * v - (be[-1] * V[-2] if j > 0 else 0)
        for u in V: w = w - torch.dot(w.flatten(), u.flatten()) * u   # full reorth
        b = w.norm().item()
        if b < 1e-9 or j == k - 1: break
        be.append(b); v = w / b; V.append(v)
    m = len(al)
    Tm = np.diag(al) + np.diag(be[:m - 1], 1) + np.diag(be[:m - 1], -1)
    ev, evec = np.linalg.eigh(Tm)
    c = evec[:, 0]
    out = sum(float(c[i]) * V[i] for i in range(m))
    return out, ev[0]


# energy shift so environments stay O(1)
E0 = args.E0
shift = -E0 / N
Wg = []
for k in range(N):
    w = W[k].copy()
    col = 0 if k == N - 1 else 1
    w[0, :, :, col] += shift * np.eye(2)
    Wg.append(T(w))
Wg32 = [w.to(f32) for w in Wg]


def epath(side, k): return os.path.join(args.envdir, f"{side}{k}.pt")
def esave(side, k, t): torch.save(t.cpu(), epath(side, k))
def eload(side, k): return torch.load(epath(side, k), weights_only=True).to(dev)


def logj(**kw):
    with open(args.log, "a") as f: f.write(json.dumps(kw) + "\n")
    print(json.dumps(kw), flush=True)


# ---- initial right environments (input right-canonical: A[1..] right isometries) ----
t0 = time.time()
Rv = torch.ones((1, 1, 1), dtype=f64, device=dev); esave("R", N, Rv)
for k in range(N - 1, 0, -1):
    Rv = rstep(Rv, T(A[k]), Wg[k]); esave("R", k, Rv)
Lv = torch.ones((1, 1, 1), dtype=f64, device=dev); esave("L", 0, Lv)
a0 = T(A[0])
e_cur = (torch.dot(hx1(Lv, Wg[0], Rv, a0).flatten(), a0.flatten()) / a0.norm() ** 2).item() - shift * N
logj(stage="init", E=e_cur, secs=round(time.time() - t0, 1), wmax=wmax, gates=len(gates))
A[0] = A[0] / np.linalg.norm(A[0])


def update1(k, direction, e_cur):
    Lv, Rv = eload("L", k), eload("R", k + 1)
    x = T(A[k]); x = x / x.norm()
    L32, R32, W32 = Lv.to(f32), Rv.to(f32), Wg32[k]
    y, _ = lanczos(lambda v: hx1(L32, W32, R32, v), x.to(f32), args.lanczos)
    y = y.to(f64); y = y / y.norm()
    e_new = torch.dot(hx1(Lv, Wg[k], Rv, y).flatten(), y.flatten()).item() - shift * N
    acc = e_new < e_cur
    if acc: x, e_cur = y, e_new
    Dl, d, Dr = x.shape
    if direction > 0:
        q, r = torch.linalg.qr(x.reshape(Dl * d, Dr))
        A[k] = q.reshape(Dl, d, -1).cpu().numpy()
        A[k + 1] = (r @ T(A[k + 1]).reshape(r.shape[1], -1)).reshape(r.shape[0], 2, -1).cpu().numpy()
        esave("L", k + 1, lstep(Lv, T(A[k]), Wg[k]))
    else:
        q, r = torch.linalg.qr(x.reshape(Dl, d * Dr).T)
        A[k] = q.T.reshape(-1, d, Dr).cpu().numpy()
        A[k - 1] = (T(A[k - 1]).reshape(-1, Dl) @ r.T).reshape(A[k - 1].shape[0], 2, -1).cpu().numpy()
        esave("R", k, rstep(Rv, T(A[k]), Wg[k]))
    return e_cur, acc


def update2(k, direction, e_cur):
    """two-site on (k,k+1); truncate to dmax; accept if FP64 energy of truncated state is lower."""
    Lv, Rv = eload("L", k), eload("R", k + 2)
    a, b = T(A[k]), T(A[k + 1])
    x = torch.tensordot(a, b, ([2], [0])); x = x / x.norm()
    L32, R32 = Lv.to(f32), Rv.to(f32)
    y, _ = lanczos(lambda v: hx2(L32, Wg32[k], Wg32[k + 1], R32, v), x.to(f32), args.lanczos)
    y = y.to(f64)
    Dl, Dr = y.shape[0], y.shape[3]
    U, S, Vh = torch.linalg.svd(y.reshape(Dl * 2, 2 * Dr), full_matrices=False)
    m = min(args.dmax, int((S > 1e-14 * S[0]).sum()))
    trunc = (S[m:] ** 2).sum().item() / (S ** 2).sum().item()
    U, S, Vh = U[:, :m], S[:m], Vh[:m]
    if direction > 0: na, nb = U.reshape(Dl, 2, m), (torch.diag(S) @ Vh).reshape(m, 2, Dr)
    else: na, nb = (U @ torch.diag(S)).reshape(Dl, 2, m), Vh.reshape(m, 2, Dr)
    z = torch.tensordot(na, nb, ([2], [0])); z = z / z.norm()
    e_new = torch.dot(hx2(Lv, Wg[k], Wg[k + 1], Rv, z).flatten(), z.flatten()).item() - shift * N
    acc = e_new < e_cur
    if acc:
        e_cur = e_new
        A[k], A[k + 1] = na.cpu().numpy(), nb.cpu().numpy()
    else:                       # keep old tensors; just move gauge
        if direction > 0:
            q, r = torch.linalg.qr(a.reshape(-1, a.shape[2]))
            A[k] = q.reshape(a.shape[0], 2, -1).cpu().numpy()
            A[k + 1] = torch.tensordot(r, b, ([1], [0])).cpu().numpy()
        else:
            q, r = torch.linalg.qr(b.reshape(b.shape[0], -1).T)
            A[k + 1] = q.T.reshape(-1, 2, b.shape[2]).cpu().numpy()
            A[k] = torch.tensordot(a, r.T, ([2], [0])).cpu().numpy()
    if direction > 0: esave("L", k + 1, lstep(Lv, T(A[k]), Wg[k]))
    else: esave("R", k + 1, rstep(Rv, T(A[k + 1]), Wg[k + 1]))
    return e_cur, acc, trunc


for sw in range(args.sweeps):
    for direction in (+1, -1):
        t0 = time.time(); nacc = 0; e_start = e_cur; tmax = 0.0
        if args.mode == "1s":
            rng = range(0, N - 1) if direction > 0 else range(N - 1, 0, -1)
            for k in rng:
                e_cur, acc = update1(k, direction, e_cur); nacc += acc
        else:
            rng = range(0, N - 1) if direction > 0 else range(N - 2, -1, -1)
            for k in rng:
                e_cur, acc, tr = update2(k, direction, e_cur); nacc += acc; tmax = max(tmax, tr)
        p21.save_mps(args.out, order, A)
        logj(stage="halfsweep", sweep=sw, dir=direction, mode=args.mode, E=e_cur, dE=e_cur - e_start,
             accepted=nacc, max_trunc=tmax, secs=round(time.time() - t0, 1),
             maxD=max(p21.bond_dims(A)))
