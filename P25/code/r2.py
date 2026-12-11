"""R2 red team for the N=400 candidate.
python r2.py candidate.txt table.txt
1. alignment to the table code (ICP/Kabsch): how far did points move?
2. contact graphs (pairs within 1e-10 of the max cosine), rattlers
3. KKT certificate: lambda >= 0 on contacts, sum 1, tangential sum lambda*grad cos ~ 0 (LP)
4. independent polish with SLSQP (different algorithm from the SLP used in the search)
"""
import sys
import numpy as np
from scipy.optimize import linprog, minimize
from scipy.spatial import cKDTree


def unit(X):
    return X / np.linalg.norm(X, axis=1, keepdims=True)


def maxcos(U):
    G = U @ U.T
    np.fill_diagonal(G, -2)
    return G.max()


def contacts(U, tol):
    G = U @ U.T
    np.fill_diagonal(G, -2)
    I, J = np.nonzero(np.triu(G > G.max() - tol, 1))
    return I, J, G


def align(A, B):
    """index correspondence is kept by the search (points are only moved), so align with Kabsch on the
    identity matching and return per-point angular displacements after removing the global rotation."""
    u, _, vt = np.linalg.svd(A.T @ B)
    R = vt.T @ np.diag([1, 1, np.sign(np.linalg.det(vt.T @ u.T))]) @ u.T
    rot = np.arccos(np.clip((np.trace(R) - 1) / 2, -1, 1))
    return np.arccos(np.clip(((A @ R.T) * B).sum(1), -1, 1)), rot


def kkt(U, tol=1e-10):
    I, J, G = contacts(U, tol)
    n, m = len(U), len(I)
    c = G[I, J]
    gi = U[J] - c[:, None] * U[I]
    gj = U[I] - c[:, None] * U[J]
    # project onto tangent plane is automatic (gi . U[I] = 0). Build 3N x m matrix of gradients.
    A = np.zeros((3 * n, m))
    for k in range(m):
        A[3 * I[k]:3 * I[k] + 3, k] = gi[k]
        A[3 * J[k]:3 * J[k] + 3, k] = gj[k]
    # min sum(e+ + e-) s.t. A lam - e+ + e- = 0, sum lam = 1, lam, e >= 0
    nv = m + 6 * n
    obj = np.r_[np.zeros(m), np.ones(6 * n)]
    Aeq = np.zeros((3 * n + 1, nv))
    Aeq[:3 * n, :m] = A
    Aeq[:3 * n, m:m + 3 * n] = -np.eye(3 * n)
    Aeq[:3 * n, m + 3 * n:] = np.eye(3 * n)
    Aeq[-1, :m] = 1
    beq = np.r_[np.zeros(3 * n), 1]
    r = linprog(obj, A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * nv, method='highs')
    lam = r.x[:m]
    return m, r.fun, (lam > 1e-9).sum(), lam.min(), lam.max()


def slsqp_polish(U, iters=200):
    n = len(U)
    a = np.where(np.abs(U[:, :1]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    e1 = unit(np.cross(U, a)); e2 = np.cross(U, e1)
    I, J, G = contacts(U, 5e-3)
    t0 = maxcos(U)

    def pts(z):
        d = z[:2 * n].reshape(n, 2)
        return U + d[:, :1] * e1 + d[:, 1:] * e2

    def cons(z):
        P = pts(z); nr = np.linalg.norm(P, axis=1)
        return z[-1] - (P[I] * P[J]).sum(1) / (nr[I] * nr[J])

    def jac(z):
        P = pts(z); nr = np.linalg.norm(P, axis=1); Q = P / nr[:, None]
        c = (Q[I] * Q[J]).sum(1)
        gi = (Q[J] - c[:, None] * Q[I]) / nr[I][:, None]
        gj = (Q[I] - c[:, None] * Q[J]) / nr[J][:, None]
        Jm = np.zeros((len(I), 2 * n + 1))
        r = np.arange(len(I))
        Jm[r, 2 * I] = -(gi * e1[I]).sum(1); Jm[r, 2 * I + 1] = -(gi * e2[I]).sum(1)
        Jm[r, 2 * J] = -(gj * e1[J]).sum(1); Jm[r, 2 * J + 1] = -(gj * e2[J]).sum(1)
        Jm[:, -1] = 1
        return Jm

    z0 = np.r_[np.zeros(2 * n), t0]
    obj = lambda z: z[-1]
    gobj = lambda z: np.r_[np.zeros(2 * n), 1.0]
    r = minimize(obj, z0, jac=gobj, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons, 'jac': jac}],
                 options={'maxiter': iters, 'ftol': 1e-16})
    V = unit(pts(r.x))
    return V, maxcos(V), r.message


if __name__ == '__main__':
    C = unit(np.loadtxt(sys.argv[1], delimiter=','))
    T = unit(np.loadtxt(sys.argv[2], delimiter=','))
    print(f'candidate maxcos {maxcos(C):.16f}   table code maxcos {maxcos(T):.16f}   diff {maxcos(T)-maxcos(C):.4e}')
    ang, rot = align(C, T)
    print(f'alignment to table code (same point order, global rotation {rot:.3e} rad removed): per-point '
          f'displacement max {ang.max():.3e} rad, median {np.median(ang):.3e}, >1e-3 rad: {(ang > 1e-3).sum()} points '
          f'(min angle ~0.1853 rad)')
    ci = set(zip(*contacts(C, 1e-10)[:2])); ti = set(zip(*contacts(T, 1e-10)[:2]))
    print(f'contact graphs: candidate {len(ci)}, table {len(ti)}, common {len(ci & ti)}, '
          f'only candidate {len(ci - ti)}, only table {len(ti - ci)}')
    for name, U in (('candidate', C), ('table', T)):
        for tol in (1e-12, 1e-10, 1e-8):
            I, J, _ = contacts(U, tol)
            deg = np.bincount(np.r_[I, J], minlength=len(U))
            print(f'{name}: tol {tol:.0e}: contacts {len(I)}, rattlers (deg 0) {(deg == 0).sum()}, max deg {deg.max()}')
        m, res, nz, lmin, lmax = kkt(U)
        print(f'{name}: KKT LP over {m} contacts: min ||sum lam grad||_1 = {res:.3e} with sum lam = 1, '
              f'{nz} positive multipliers, lam range [{lmin:.2e}, {lmax:.2e}]')
    rng = np.random.default_rng(7)
    for sig in (1e-7, 1e-6):
        V, c, msg = slsqp_polish(unit(C + rng.normal(0, sig, C.shape)))
        print(f'SLSQP from candidate+N(0,{sig:.0e}): maxcos {c:.16f} (candidate {maxcos(C):.16f}) [{msg}]')
