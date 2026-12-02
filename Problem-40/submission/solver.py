"""Fourier-Galerkin in x, continuous polynomial spectral elements in z.
Positive Fourier coefficients use the exp(+ikx) convention, without a factor 2.
"""

import itertools

import numpy as np
from numpy.polynomial import Polynomial
from scipy import sparse as sp
from scipy.fft import next_fast_len
from scipy.interpolate import CubicHermiteSpline
from scipy.linalg import cholesky, solve_triangular
from scipy.sparse.linalg import splu


def knots():
    lower = np.r_[0.0, 2.0 ** np.arange(-12, 0)]
    return np.r_[lower, 1 - lower[-2::-1]]


def bases(degree):
    nodes = np.arange(degree + 1) / degree
    return [
        Polynomial.fromroots(np.delete(nodes, i))
        / np.prod(nodes[i] - np.delete(nodes, i))
        for i in range(degree + 1)
    ]


class Model:
    def __init__(self, harmonics, cutoff, degree, refine=1, flow_knots=None):
        if not 1 <= harmonics <= cutoff or not 1 <= degree <= 10 or refine < 1:
            raise ValueError(
                "Require 1 <= harmonics <= cutoff, degree in [1,10], and refine >= 1"
            )
        self.harmonics, self.cutoff, self.degree = harmonics, cutoff, degree
        self.knots = z = knots() if flow_knots is None else np.asarray(flow_knots)
        self.edges = edges = np.r_[
            np.concatenate(
                [
                    np.linspace(l, r, refine, endpoint=False)
                    for l, r in itertools.pairwise(z)
                ]
            ),
            1.0,
        ]
        h = np.diff(edges)
        q, w = np.polynomial.legendre.leggauss(degree + 3)
        t = (q + 1) / 2
        self.zq = (edges[:-1, None] + h[:, None] * t).ravel()
        self.weight = (h[:, None] * w / 2).ravel()
        basis = bases(degree)
        n = len(h) * degree + 1
        rows = np.arange(len(self.zq)).reshape(-1, len(t), 1)
        cols = np.arange(len(h))[:, None, None] * degree + np.arange(degree + 1)

        def evaluation(values):
            val, row, col = np.broadcast_arrays(values, rows, cols)
            return sp.coo_matrix(
                (val.ravel(), (row.ravel(), col.ravel())), shape=(len(self.zq), n)
            ).tocsr()[:, 1:-1]

        self.V = evaluation(np.stack([b(t) for b in basis], -1))
        self.D = evaluation(
            np.stack([b.deriv()(t) for b in basis], -1) / h[:, None, None]
        )
        self.M = self.V.T @ self.V.multiply(self.weight[:, None])
        self.K = self.D.T @ self.D.multiply(self.weight[:, None])
        dofs = np.eye(2 * len(z))[:, 2:-2]
        spline = CubicHermiteSpline(z, dofs[::2], dofs[1::2])
        self.H, self.Hz, self.Hzz = [spline(self.zq, nu=i) for i in range(3)]
        self.m = np.arange(-cutoff, cutoff + 1)
        self.pad = next_fast_len(4 * cutoff + 2 * harmonics + 1)

    def whiten(self, L):
        result = []
        for j in range(1, self.harmonics + 1):
            lap = self.Hzz - (2 * np.pi * j / L) ** 2 * self.H
            R = cholesky(2 * lap.T @ (lap * self.weight[:, None]))
            result.append(solve_triangular(R, np.eye(len(R))))
        return np.array(result)

    def solve(self, C, L, pe, gradient=False, fields=False):
        # C is (positive Fourier harmonic, interior Hermite value/slope DOF).
        if L <= 0 or pe <= 0 or C.shape != (self.harmonics, self.H.shape[1]):
            raise ValueError("Invalid flow parameters or coefficient shape")
        alpha = 2 * np.pi / L
        ks = alpha * np.arange(1, len(C) + 1)
        f, uz, fzz = [A @ C.T for A in (self.H, self.Hz, self.Hzz)]
        lap = fzz - f * ks**2
        weight = self.weight[:, None]
        energy = 2 * np.sum(weight * abs(lap) ** 2)
        if not np.isfinite(energy) or energy <= 0:
            raise ValueError("The streamfunction must have finite positive enstrophy")
        scale = pe / np.sqrt(energy)
        w = -1j * ks * f * scale
        k = self.m * alpha
        V, D = self.V, self.D
        M, K = self.M, self.K
        nm = len(k)
        sine = not np.any(C.real)
        if sine:
            factors = np.where(self.m == 0, 1.0, 2**-0.5)
            mirror = sp.csc_matrix(
                (factors, (np.arange(nm), abs(self.m))), shape=(nm, self.cutoff + 1)
            )
        mid = (self.V.shape[1] + 1) // 2
        fold = (
            sine
            and np.array_equal(C, reflect(C))
            and np.array_equal(self.edges, 1 - self.edges[::-1])
            and len(self.edges) % 2 == 1
        )
        if fold:
            # At the midplane even temperature modes vanish and odd modes
            # have zero normal derivative. Integrate the weak form below it.
            nq = len(self.zq) // 2
            V, D = V[:nq, :mid], D[:nq, :mid]
            M = V.T @ V.multiply(weight[:nq])
            K = D.T @ D.multiply(weight[:nq])
        reduced_k = k[self.cutoff :] if sine else k
        compact = fold and self.cutoff >= 80
        terms = [(sp.eye(len(reduced_k)), K), (sp.diags(reduced_k**2), M)]
        if not compact:
            A = sum(sp.kron(x, z, format="csc") for x, z in terms)
            adv = sp.csc_matrix(A.shape, dtype=float if sine else complex)
        rhs = np.zeros((nm, self.V.shape[1]), complex)
        for j in range(len(C)):
            if not np.any(C[j]):
                continue
            s = j + 1
            shift = sp.diags(np.ones(nm - s), -s, shape=(nm, nm))
            wx = V.T @ D.multiply((weight[:, 0] * w[:, j])[: V.shape[0], None])
            ux = V.T @ V.multiply((weight[:, 0] * uz[:, j] * scale)[: V.shape[0], None])
            if sine:
                pair = [
                    (mirror.T @ shift @ mirror, wx.real),
                    (mirror.T @ shift @ sp.diags(k) @ mirror, -ux.imag),
                ]
                if compact:
                    terms.extend(pair)
                    terms.extend([(-x.T, z.T) for x, z in pair])
                else:
                    block = sum(sp.kron(x, z, format="csc") for x, z in pair)
            else:
                block = sp.kron(shift, wx, format="csc") + sp.kron(
                    shift @ sp.diags(1j * k), ux, format="csc"
                )
            if not compact:
                adv += block - block.conj().T
            rhs[self.cutoff + s] = self.V.T @ (weight[:, 0] * w[:, j])
            rhs[self.cutoff - s] = rhs[self.cutoff + s].conj()
        if not compact:
            matrix = (A + adv).tocsc()
            del A, adv, block
        if fold:
            keep = np.ones((self.cutoff + 1, mid), bool)
            keep[::2, -1] = False
            # The full-domain load at a free midplane node is twice its
            # half-domain value for a reflection-symmetric quadrature rule.
            small_rhs = (mirror.T @ rhs.real)[:, :mid].copy()
            small_rhs[:, -1] *= 0.5
            mask = keep.ravel()
            if compact:
                from banded import ElementLU

                lu = ElementLU(terms, keep, self.degree)
            else:
                lu = splu(matrix[mask, :][:, mask])
        else:
            lu = splu(matrix)
        if sine:

            def solve_rhs(trans):
                if fold:
                    lower = np.zeros_like(small_rhs)
                    lower[keep] = lu.solve(small_rhs[keep], trans=trans)
                    parity = (-1) ** (1 + np.arange(self.cutoff + 1))[:, None]
                    return mirror @ np.c_[lower, parity * lower[:, -2::-1]]
                small = lu.solve((mirror.T @ rhs.real).ravel(), trans=trans)
                return mirror @ small.reshape(-1, V.shape[1])
        else:

            def solve_rhs(trans):
                return lu.solve(rhs.ravel(), trans=trans).reshape(rhs.shape)

        t = solve_rhs("N")
        nu = 1 + np.vdot(rhs, t).real
        if not gradient and not fields:
            return nu
        a = solve_rhs("H")
        if fields:
            return nu, t, a

        def phys(coef):
            pad = np.zeros((coef.shape[0], self.pad), complex)
            pad[:, self.m % self.pad] = coef
            return np.fft.ifft(pad, axis=1, norm="forward").real

        V, D = self.V, self.D
        ft = V @ t.T
        fa = V @ a.T
        # delta Nu = (a+t,delta w) - (a,delta u.grad t)
        av = phys(fa)
        tx = phys(ft * (1j * k))
        uz_sens = -av * tx
        w_sens = av + phys(ft) - av * phys(D @ t.T)

        def fourier(s):
            return np.fft.rfft(s, axis=1, norm="forward")[:, 1 : 1 + len(C)]

        g = (
            2
            * scale
            * (
                self.Hz.T @ (weight * fourier(uz_sens))
                + self.H.T @ (weight * fourier(w_sens) * (1j * ks))
            )
        ).T
        radial = np.vdot(g, C).real
        dEhalf = 2 * (self.Hzz.T @ (weight * lap) - self.H.T @ (weight * lap * ks**2)).T
        g -= radial * dEhalf / energy
        # All unnormalized advective terms (including rhs) scale as L^-1.
        dlogL = -radial + 2 * np.sum(weight * (fa.conj() * ft * k**2).real)
        dlogL -= (
            radial * 2 * np.sum(weight * (lap.conj() * 2 * f * ks**2).real) / energy
        )
        return nu, g, dlogL


def reflect(C):
    grouped = C.reshape(len(C), -1, 2)
    signs = (-1) ** np.arange(len(C))[:, None, None] * np.array([1, -1])
    return (grouped[:, ::-1, :] * signs).reshape(C.shape)


def load_flow(path):
    with np.load(path, allow_pickle=False) as flow:
        assert len(flow["knots"]) * 2 - 4 == flow["C"].shape[1]
        return flow["C"], float(flow["L"]), float(flow["Pe"])
