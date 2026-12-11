"""Mod-m comb specialisation (optimisation only): v_i supported on k = res_i (mod m).
Then X_ij[a,b] != 0 only if a-b = res_i-res_j (mod m), so sigma_B and sigma_RB are block diagonal
in the class c = (a - res_i) mod m. Exact restructuring of symopt.value_grad (same numbers)."""
import numpy as np

LN2 = np.log(2.0)

class CombKernel:
    def __init__(self, base, m, res):
        """base: Kernel or FastKernel (sectors with Kn[a,b,k], Lidx). Compact params: x_i[t] = v_i[res_i + m t]."""
        self.m, self.res, self.K = m, res, base.K
        K = base.K
        self.kidx = [np.arange(r, K + 1, m) for r in res]           # k values per vector
        self.n = [len(ki) for ki in self.kidx]
        self.sectors = []
        for N, mult, Kn, Lidx in base.sectors:
            A = Kn.shape[0]
            classes = []
            for c in range(m):
                # RB basis for class c: (i, a) with (a - res_i) % m == c
                rows = [np.arange(A)[(np.arange(A) - r) % m == c] for r in res]
                pairs = {}
                for i in range(2):
                    for j in range(2):
                        ai, bj = rows[i], rows[j]
                        ks = self.kidx[i]
                        sub = Kn[np.ix_(ai, bj, ks)]                    # (na, nb, nk)
                        L = Lidx[np.ix_(ai, bj, ks)]                    # l values
                        okl = ((L - res[j]) % m == 0)
                        tl = np.where(okl, (L - res[j]) // m, 0)
                        tl = np.clip(tl, 0, self.n[j] - 1)
                        sub = np.where(okl & (L <= K), sub, 0.0)
                        pairs[(i, j)] = (sub, tl)
                classes.append((rows, pairs))
            self.sectors.append((N, mult, classes))

    def value_grad(self, xs, need_grad=True):
        Ic = 0.0
        gs = [np.zeros(n) for n in self.n]
        for N, mult, classes in self.sectors:
            for rows, pairs in classes:
                X = {}
                for (i, j), (sub, tl) in pairs.items():
                    X[(i, j)] = (sub * xs[j][tl]) @ xs[i]
                # B part of this class: sigma_B restricted to a with (a - res_0)%m==c uses X_00 rows[0]
                # sigma_B = X_00 + X_11 on the SAME a-index; classes for B: a%m. Handle B separately below.
                Y = np.block([[X[(0, 0)], X[(0, 1)]], [X[(1, 0)], X[(1, 1)]]])
                Y = 0.5 * (Y + Y.T)
                er, Ur = np.linalg.eigh(Y); er = np.maximum(er, 1e-300)
                Ic -= mult * (-np.sum(er * np.log2(er)))
                if need_grad:
                    GR = (Ur * (np.log2(er) + 1 / LN2)) @ Ur.T
                    n0 = len(rows[0])
                    blk = {(0, 0): GR[:n0, :n0], (0, 1): GR[:n0, n0:], (1, 0): GR[n0:, :n0], (1, 1): GR[n0:, n0:]}
                    for (i, j), (sub, tl) in pairs.items():
                        H = blk[(i, j)]
                        W = H[:, :, None] * sub          # tr(G_ij^T X_ij) with G symmetric: sum_ab G[a,b] X[a,b]
                        gs[i] += mult * (W * xs[j][tl]).reshape(-1, W.shape[2]).sum(0)
                        gs[j] += mult * np.bincount(tl.ravel(), weights=(W * xs[i][None, None, :]).ravel(), minlength=self.n[j])
            # B part: classes by a % m; X_ii restricted to rows with (a - res_i)%m == c for each c
            for c in range(self.m):
                XB = 0.0; parts = []
                for i in range(2):
                    # find class index c_i such that rows[i] == a%m==c  -> c_i = (c - res_i) % m
                    ci = (c - self.res[i]) % self.m
                    rows, pairs = classes[ci]
                    sub, tl = pairs[(i, i)]
                    parts.append((i, sub, tl))
                    XB = XB + (sub * xs[i][tl]) @ xs[i]
                XB = 0.5 * (XB + XB.T)
                eb, Ub = np.linalg.eigh(XB); eb = np.maximum(eb, 1e-300)
                Ic += mult * (-np.sum(eb * np.log2(eb)))
                if need_grad:
                    GB = (Ub * (np.log2(eb) + 1 / LN2)) @ Ub.T
                    for i, sub, tl in parts:
                        W = GB[:, :, None] * sub
                        gs[i] -= mult * (W * xs[i][tl]).reshape(-1, W.shape[2]).sum(0)
                        gs[i] -= mult * np.bincount(tl.ravel(), weights=(W * xs[i][None, None, :]).ravel(), minlength=self.n[i])
        return Ic, gs
