"""R1: multistart Newton search for planar CCs of n equal masses (m=1, lambda=1).
Equations: F_i(q) = sum_{j!=i} (q_j-q_i)/r_ij^3 + (q_i - c) = 0, c = centre of mass.
Batched Gauss-Newton with minimum-norm steps (pinv); dedupe by sorted mutual distances.
"""
import os, sys, json, time
os.environ.setdefault("OMP_NUM_THREADS", "4"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "4"); os.environ.setdefault("MKL_NUM_THREADS", "4")
import numpy as np

def F_and_J(Q):
    # Q: (B,n,2)
    B, n, _ = Q.shape
    D = Q[:, None, :, :] - Q[:, :, None, :]          # D[b,i,j] = q_j - q_i
    r2 = (D**2).sum(-1)
    idx = np.arange(n)
    r2[:, idx, idx] = 1.0
    r = np.sqrt(r2)
    inv3 = 1.0 / (r2 * r); inv3[:, idx, idx] = 0.0
    inv5 = inv3 / r2; inv5[:, idx, idx] = 0.0
    c = Q.mean(1, keepdims=True)
    F = (D * inv3[..., None]).sum(2) + (Q - c)
    # Jacobian: dF_i/dq_j (2x2 blocks)
    # pair term T_ij = (q_j-q_i)/r^3; dT_ij/dq_j = I/r^3 - 3 d d^T / r^5 =: K_ij ; dT_ij/dq_i = -K_ij
    I2 = np.eye(2)
    K = inv3[..., None, None] * I2 - 3.0 * inv5[..., None, None] * (D[..., :, None] * D[..., None, :])
    K[:, idx, idx] = 0.0
    J = np.zeros((B, n, 2, n, 2))
    for i in range(n):
        J[:, i, :, :, :] = np.transpose(K[:, i], (0, 2, 1, 3))  # dF_i/dq_j = K_ij  (B,2,n,2)
        J[:, i, :, i, :] -= K[:, i].sum(1)
    # (q_i - c) part
    for i in range(n):
        for j in range(n):
            J[:, i, :, j, :] += ((1.0 if i == j else 0.0) - 1.0 / n) * I2
    return F.reshape(B, 2 * n), J.reshape(B, 2 * n, 2 * n)

def newton(Q, iters=60, tol=1e-13):
    B, n, _ = Q.shape
    ok = np.zeros(B, bool)
    for it in range(iters):
        F, J = F_and_J(Q)
        nf = np.abs(F).max(1)
        ok = nf < tol
        if ok.all(): break
        step = np.einsum('bij,bj->bi', np.linalg.pinv(J, rcond=1e-10), F)
        # damp huge steps
        sn = np.abs(step).max(1, keepdims=True)
        step = step * np.minimum(1.0, 0.5 / np.maximum(sn, 1e-300))
        Q = Q - step.reshape(B, n, 2)
        bad = ~np.isfinite(Q).all((1, 2)) | (np.abs(Q).max((1, 2)) > 50)
        if bad.any():
            Q[bad] = np.random.uniform(-1, 1, (bad.sum(), n, 2)) * 0  # park; will be rejected
    F, J = F_and_J(Q)
    nf = np.abs(F).max(1)
    return Q, nf

def key(q):
    d = np.sqrt(((q[:, None] - q[None]) ** 2).sum(-1))
    iu = np.triu_indices(len(q), 1)
    return np.sort(d[iu])

def main(n=8, nstarts=20000, batch=2000, seed=1, out='classes.json'):
    rng = np.random.default_rng(seed)
    classes = []
    t0 = time.time()
    conv = 0
    for s in range(0, nstarts, batch):
        B = min(batch, nstarts - s)
        # random starts in a disk of radius ~1.6 (plausible scale for lambda=1, n=8)
        rad = 1.8 * np.sqrt(rng.random((B, n))); th = 2 * np.pi * rng.random((B, n))
        Q0 = np.stack([rad * np.cos(th), rad * np.sin(th)], -1)
        Q, nf = newton(Q0)
        for b in np.nonzero(nf < 1e-11)[0]:
            q = Q[b] - Q[b].mean(0)
            d = key(q)
            if d.min() < 1e-3 or not np.isfinite(d).all(): continue
            conv += 1
            for C in classes:
                if np.abs(C['key'] - d).max() < 1e-7:
                    C['hits'] += 1; break
            else:
                classes.append({'key': d, 'q': q, 'hits': 1, 'first': s + int(b)})
        print(f"{s+B} starts, {conv} converged, {len(classes)} classes, {time.time()-t0:.1f}s", flush=True)
    classes.sort(key=lambda C: -C['key'].max())
    res = []
    for C in classes:
        q = C['q']
        I = float((q ** 2).sum())
        res.append({'I': I, 'hits': C['hits'], 'first': C['first'], 'q': q.tolist(), 'maxdist': float(C['key'].max()), 'mindist': float(C['key'].min())})
    json.dump(res, open(out, 'w'), indent=1)
    return res

if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    N = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    out = sys.argv[4] if len(sys.argv) > 4 else f'classes_n{n}.json'
    res = main(n, N, seed=seed, out=out)
    for k, C in enumerate(res):
        print(k, f"I={C['I']:.10f} hits={C['hits']} maxd={C['maxdist']:.6f} mind={C['mindist']:.6f}")
