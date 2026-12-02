"""Block Thomas solve directly from horizontal and vertical Galerkin factors."""

import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse import hstack


class ElementLU:
    def __init__(self, terms, keep, degree):
        self.keep = keep
        modes, nz = keep.shape
        self.modes = modes
        self.degree = degree
        self.horizontal = hstack([x.reshape((-1, 1)) for x, z in terms], format="csr")
        self.vertical = np.zeros((nz, 2 * degree + 1, len(terms)))
        for q, (x, z) in enumerate(terms):
            for d in range(-degree, degree + 1):
                start = max(0, -d)
                values = z.diagonal(d)
                self.vertical[start : start + len(values), d + degree, q] = values
        nodes = np.arange(nz)
        groups = (nodes + 1) // degree
        self.blocks = [nodes[groups == g] for g in np.unique(groups)]
        self.edge = [
            int(keep[:, ids[0]].sum()) if (ids[0] + 1) % degree == 0 else 0
            for ids in self.blocks
        ]
        # Input and output pack Fourier index first, elimination packs node first.
        self.order = np.argsort(np.broadcast_to(nodes, keep.shape)[keep], kind="stable")
        self.cut = np.r_[0, np.cumsum([keep[:, z].sum() for z in self.blocks])]

    def block(self, rows, cols, transpose):
        if transpose:
            return self.block(cols, rows, False).T
        offset = cols[None, :] - rows[:, None]
        weights = self.vertical[
            rows[:, None], np.clip(offset + self.degree, 0, 2 * self.degree)
        ].copy()
        weights[abs(offset) > self.degree] = 0
        dense = (self.horizontal @ weights.reshape(-1, weights.shape[-1]).T).T
        dense = dense.reshape(len(rows), len(cols), self.modes, self.modes).transpose(
            0, 2, 1, 3
        )
        return dense.reshape(len(rows) * self.modes, -1)[self.keep[:, rows].T.ravel()][
            :, self.keep[:, cols].T.ravel()
        ]

    def solve(self, rhs, trans="N"):
        # The current block contains its left interface and all interior nodes.
        # Store its response to the next interface, never the global sparse LU.
        transpose = trans != "N"
        b = rhs[self.order].copy()
        responses = []
        for i, ids in enumerate(self.blocks):
            a, end = self.cut[i : i + 2]
            diagonal = self.block(ids, ids, transpose)
            if i:
                prev = self.blocks[i - 1]
                left = self.block(ids[:1], prev, transpose)
                edge = self.edge[i]
                diagonal[:edge, :edge] -= left @ responses[-1]
                b[a : a + edge] -= left @ b[self.cut[i - 1] : a]
            factor = lu_factor(diagonal, check_finite=False)
            b[a:end] = lu_solve(factor, b[a:end], check_finite=False)
            if i + 1 < len(self.blocks):
                right = self.block(ids, self.blocks[i + 1][:1], transpose)
                responses.append(lu_solve(factor, right, check_finite=False))
        for i in reversed(range(len(responses))):
            a, end = self.cut[i : i + 2]
            b[a:end] -= responses[i] @ b[end : end + self.edge[i + 1]]
        result = np.empty_like(rhs)
        result[self.order] = b
        return result
