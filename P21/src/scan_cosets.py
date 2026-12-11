"""Scan real 2-qubit Clifford classes on every adjacent MPS pair of a right-canonical D=1024 state.
A gate on positions (k,k+1) only changes the Schmidt spectrum of cut k, so for each cut we report
discarded weight at D=1024 and D=512 and entropy for G^dag theta, for every class rep G.
usage: scan_cosets.py in.npz out.json"""
import sys, json, itertools, numpy as np, torch, p21

dev = "cuda"; f64 = torch.float64
H = np.array([[1, 1], [1, -1]]) / np.sqrt(2); Z = np.diag([1., -1]); I2 = np.eye(2)
gens = {"H0": np.kron(H, I2), "H1": np.kron(I2, H), "Z0": np.kron(Z, I2), "Z1": np.kron(I2, Z),
        "CX01": np.eye(4)[[0, 1, 3, 2]], "CZ": np.diag([1., 1, 1, -1]), "SWAP": np.eye(4)[[0, 2, 1, 3]]}


def key(m):
    m = m / (m.flat[np.argmax(np.abs(m) > 1e-9)])   # fix sign by first nonzero
    return tuple(np.round(m, 6).flatten())


# BFS: real Clifford group (mod sign) with shortest gate words
grp = {key(np.eye(4)): (np.eye(4), [])}
frontier = [(np.eye(4), [])]
while frontier:
    nxt = []
    for m, w in frontier:
        for g, gm in gens.items():
            mm = gm @ m; k = key(mm)
            if k not in grp: grp[k] = (mm, w + [g]); nxt.append((mm, w + [g]))
    frontier = nxt
# classify by local-equivalence class of the "un-gate" G^dag (spectrum invariants on random states)
rng = np.random.default_rng(0)
tests = [rng.standard_normal((6, 4, 6)) for _ in range(3)]
cls = {}
for k, (m, w) in grp.items():
    sig = []
    for t in tests:
        x = np.einsum("ij,ajb->aib", m.T, t).reshape(6, 2, 2, 6).reshape(12, 12)
        sig += list(np.round(np.linalg.svd(x, compute_uv=False), 6))
    sig = tuple(sig)
    if sig not in cls or len(w) < len(cls[sig][1]): cls[sig] = (m, w)
reps = sorted(cls.values(), key=lambda v: len(v[1]))
print("group order", len(grp), "classes", len(reps), [" ".join(w) for _, w in reps], flush=True)
G = [torch.tensor(m.T, dtype=f64, device=dev) for m, _ in reps]   # G^dag

order, A = p21.load_mps(sys.argv[1])
N = p21.N
res = []
c = torch.tensor(A[0], dtype=f64, device=dev); c = c / c.norm()
for k in range(N - 1):
    b = torch.tensor(A[k + 1], dtype=f64, device=dev)
    th = torch.tensordot(c, b, ([2], [0]))               # (Dl,2,2,Dr), center
    Dl, Dr = th.shape[0], th.shape[3]
    row = {"k": k, "sites": [order[k], order[k + 1]]}
    out = []
    for gi, g in enumerate(G):
        x = torch.einsum("ij,ajb->aib", g, th.reshape(Dl, 4, Dr)).reshape(Dl * 2, 2 * Dr)
        gram = x @ x.T if x.shape[0] <= x.shape[1] else x.T @ x
        p = torch.linalg.eigvalsh(gram).flip(0).clamp(min=0)
        p = p / p.sum()
        out.append([float(p[1024:].sum()), float(p[512:].sum()), float(-(p[p > 0] * p[p > 0].log()).sum())])
    row["t1024"], row["t512"], row["S"] = [list(v) for v in zip(*out)]
    res.append(row)
    print(k, row["sites"], "id t1024 %.2e S %.3f | best t1024 %.2e (cls %d) S %.3f" % (
        out[0][0], out[0][2], min(o[0] for o in out), int(np.argmin([o[0] for o in out])), min(o[2] for o in out)), flush=True)
    # move center right
    q, r = torch.linalg.qr(c.reshape(-1, c.shape[2]))
    c = torch.tensordot(r, b, ([1], [0]))
json.dump({"classes": [w for _, w in reps], "cuts": res}, open(sys.argv[2], "w"))
