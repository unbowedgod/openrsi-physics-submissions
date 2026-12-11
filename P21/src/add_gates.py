"""Absorb new Clifford gates into the frame: |mps'> = G^dag |mps>, clifford' = [G words] + old lines (psi unchanged).
usage: add_gates.py in.npz in_cliff.txt out.npz out_cliff.txt k:WORD [k:WORD ...]
WORD = gates joined by '+', from H0 H1 Z0 Z1 CX01 CZ SWAP, applied left-to-right; acts on MPS positions (k, k+1).
Input must be right-canonical (center at site 0); output right-canonical, bonds truncated to --dmax."""
import sys, numpy as np, p21

dmax = 1024
inp, icl, out, ocl = sys.argv[1:5]
specs = [(int(s.split(":")[0]), s.split(":")[1].split("+")) for s in sys.argv[5:]]
H = np.array([[1, 1], [1, -1]]) / np.sqrt(2); Z = np.diag([1., -1]); I2 = np.eye(2)
M = {"H0": np.kron(H, I2), "H1": np.kron(I2, H), "Z0": np.kron(Z, I2), "Z1": np.kron(I2, Z),
     "CX01": np.eye(4)[[0, 1, 3, 2]], "CZ": np.diag([1., 1, 1, -1]), "SWAP": np.eye(4)[[0, 2, 1, 3]]}
order, A = p21.load_mps(inp)
old = open(icl).read().strip().splitlines() if icl != "-" else []
new_lines = []
specs.sort()
# move center left->right, applying gates when the center reaches k
ks = {k: w for k, w in specs}
lost = 0.0
c = A[0] / np.linalg.norm(A[0])
for k in range(p21.N - 1):
    b = A[k + 1]
    if k in ks:
        G = np.eye(4)
        for g in ks[k]: G = M[g] @ G
        a, s = order[k], order[k + 1]
        relabel = ks[k] == ["SWAP"]   # pure SWAP first in circuit == relabel order, no gate line
        for g in ([] if relabel else ks[k]):
            name = {"H0": f"H {a}", "H1": f"H {s}", "Z0": f"Z {a}", "Z1": f"Z {s}", "CX01": f"CX {a} {s}",
                    "CZ": f"CZ {a} {s}", "SWAP": f"SWAP {a} {s}"}[g]
            new_lines.append(name)
        th = np.tensordot(c, b, (2, 0))
        Dl, Dr = th.shape[0], th.shape[3]
        th = np.einsum("ij,ajb->aib", G.T, th.reshape(Dl, 4, Dr)).reshape(Dl * 2, 2 * Dr)
        U, S, Vh = np.linalg.svd(th, full_matrices=False)
        m = min(dmax, len(S)); lost += (S[m:] ** 2).sum()
        A[k] = U[:, :m].reshape(Dl, 2, m)
        c = (S[:m, None] * Vh[:m]).reshape(m, 2, Dr)
        c /= np.linalg.norm(c)
        if relabel: order[k], order[k + 1] = order[k + 1], order[k]
    else:
        q, r = np.linalg.qr(c.reshape(-1, c.shape[2]))
        A[k] = q.reshape(c.shape[0], 2, -1)
        c = np.tensordot(r, b, (1, 0))
A[-1] = c
# back to right-canonical
for k in range(p21.N - 1, 0, -1):
    Dl, d, Dr = A[k].shape; q, r = np.linalg.qr(A[k].reshape(Dl, d * Dr).T)
    A[k] = q.T.reshape(-1, d, Dr); A[k - 1] = np.tensordot(A[k - 1], r.T, (2, 0))
A[0] /= np.linalg.norm(A[0])
p21.save_mps(out, order, A)
open(ocl, "w", newline="\n").write("\n".join(new_lines + old) + "\n")
print("added", len(new_lines), "gates; discarded weight", lost, "maxD", max(p21.bond_dims(A)))
