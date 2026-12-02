"""A posteriori continuum dual certificate using equilibrated Fourier fluxes.
Arb integrates polynomial products including the flux residual with ball arithmetic.
"""

import argparse

import numpy as np
from flint import acb, arb, ctx
from flint import acb_poly as Poly
from scipy import sparse as sp
from scipy.sparse.linalg import spsolve

from solver import Model, load_flow


def dotpoly(a, b):
    bstar = Poly([c.conjugate() for c in b])
    return (a * bstar).integral()(1).real


def cb(x):
    return acb(float(x.real), float(x.imag))


def lagrange(p):
    t = Poly([0, 1])
    result = []
    for i in range(p + 1):
        b = Poly([1])
        for j in range(p + 1):
            if i != j:
                b = b * (p * t - j) * (arb(1) / (i - j))
        result.append(b)
    return result


def flux_basis(p):
    # Endpoint functions and integrated shifted Legendre bubbles, exact traces.
    t = Poly([0, 1])
    basis = [1 - t]
    prev, curr = Poly([1]), 2 * t - 1
    for n in range(1, p):
        basis.append(curr.integral())
        prev, curr = (
            curr,
            ((2 * n + 1) * (2 * t - 1) * curr - n * prev) * (arb(1) / (n + 1)),
        )
    return basis + [t]


def stream_polys(model, C, alpha):
    full = np.pad(C, ((0, 0), (2, 2))).reshape(len(C), -1, 2)
    t = Poly([0, 1])
    herm = [
        1 - 3 * t * t + 2 * t**3,
        t - 2 * t * t + t**3,
        3 * t * t - 2 * t**3,
        t**3 - t * t,
    ]
    energy = arb(0)
    streams = []
    for e, (left, right) in enumerate(zip(model.edges[:-1], model.edges[1:])):
        span = np.searchsorted(model.knots, left, side="right") - 1
        h = arb(float(right)) - arb(float(left))
        width = arb(float(model.knots[span + 1])) - arb(float(model.knots[span]))
        local = Poly(
            [(arb(float(left)) - arb(float(model.knots[span]))) / width, h / width]
        )
        basis = [b(local) for b in herm]
        modes = []
        for j, row in enumerate(full):
            v0, s0 = row[span]
            v1, s1 = row[span + 1]
            psi = sum(
                b * c
                for b, c in zip(basis, [cb(v0), width * cb(s0), cb(v1), width * cb(s1)])
            )
            modes.append(psi)
            lap = (
                psi.derivative().derivative() * (1 / (h * h))
                - psi * (alpha * (j + 1)) ** 2
            )
            energy += 2 * h * dotpoly(lap, lap)
        streams.append(modes)
    return streams, energy


def flux_fit(sources, widths, k, basis):
    # Least-squares flux reconstruction. Its floating-point optimum need not
    # be trusted: the returned coefficients specify admissible test fluxes.
    n = len(basis) - 1
    x, w = np.polynomial.legendre.leggauss(n + 2)
    x, w = (x + 1) / 2, w / 2
    V = np.array([[float(b(float(t)).real) for b in basis] for t in x])
    D = np.array([[float(b.derivative()(float(t)).real) for b in basis] for t in x])
    vtv = V.T @ (w[:, None] * V)
    dtd = D.T @ (w[:, None] * D)
    h = np.array(widths, float)
    local = h[:, None, None] * vtv + dtd / (h[:, None, None] * k * k)
    ix = n * np.arange(len(h))[:, None] + np.arange(n + 1)
    row, col = np.broadcast_arrays(ix[:, :, None], ix[:, None, :])
    mat = sp.coo_matrix((local.ravel(), (row.ravel(), col.ravel()))).tocsc()
    rhs = np.zeros(mat.shape[0], complex)
    samples = np.array([[complex(f(float(t))) for t in x] for f in sources])
    np.add.at(rhs, ix, (samples * w) @ D / k**2)
    return spsolve(mat, rhs)[ix]


def certificate(file, k, p, refine, bits, upper=False):
    ctx.prec = bits
    C, L, pe = load_flow(file)
    with np.load(file) as data:
        model = Model(len(C), k, p, refine, data["knots"])
    nu, t, a = model.solve(C, L, pe, fields=True)
    xi = np.pad((t - a if upper else t + a) / 2, ((0, 0), (1, 1)))
    alpha = 2 * arb.pi() / arb(L)
    streams, energy = stream_polys(model, C, alpha)
    scale = arb(pe) / energy.sqrt()
    basis = lagrange(p)
    flow_modes = len(C)
    widths = [
        arb(float(y)) - arb(float(x)) for x, y in zip(model.edges, model.edges[1:])
    ]
    force, grad = arb(0), arb(0)
    mean_wxi = []
    sources = [[] for _ in range(k + flow_modes + 1)]

    def conj(f):
        return Poly([c.conjugate() for c in f])

    for e, h in enumerate(widths):
        X = [
            sum(
                (b * cb(c) for b, c in zip(basis, row[e * p : e * p + p + 1])), Poly([])
            )
            for row in xi[k:]
        ]
        # Impose reality exactly, including the mean mode.
        X[0] = Poly([c.real for c in X[0]])
        Xneg = [conj(v) for v in X[:0:-1]] + X
        xz = [v.derivative() * (1 / h) for v in Xneg]
        dx = [v * (acb(0, j) * alpha) for j, v in zip(range(-k, k + 1), Xneg)]
        U = {}
        for j, v in enumerate(streams[e], 1):
            u = v.derivative() * (scale / h)
            w = v * (-acb(0, j) * alpha * scale)
            U[j] = u, w
            U[-j] = conj(u), conj(w)
        corr = sum((U[j][1] * Xneg[k - j] for j in U), Poly([]))
        mean_wxi.append(corr)
        force += h * corr.integral()(1).real
        for j, v in enumerate(X):
            grad += (
                (1 if j == 0 else 2)
                * h
                * (dotpoly(xz[k + j], xz[k + j]) + (j * alpha) ** 2 * dotpoly(v, v))
            )
        for m in range(1, len(sources)):
            source = Poly([])
            for j, (u, w) in U.items():
                i = k + m - j
                if 0 <= i < len(dx):
                    source += u * dx[i] + w * xz[i]
            if upper and m in U:
                source -= U[m][1]
            sources[m].append(source)
    # For mode zero qz=mean_x(w xi)-mean_xz(w xi), exactly.
    flux = sum(h * dotpoly(v - force, v - force) for h, v in zip(widths, mean_wxi))
    fb = flux_basis(p + 4)
    for m, src in enumerate(sources[1:], 1):
        wave = m * alpha
        fitted = flux_fit(src, widths, float(wave), fb)
        for h, f, row in zip(widths, src, fitted):
            q = sum((b * cb(c) for b, c in zip(fb, row)), Poly([]))
            rem = f - q.derivative() * (1 / h)
            flux += 2 * h * (dotpoly(q, q) + dotpoly(rem, rem) / wave**2)
    if upper:
        bound = 1 + grad + flux
        micro = int((bound.upper() * 10**6).ceil().unique_fmpz())
        print(
            f"{file} K={k} p={p} refine={refine} primal={nu:.10f} "
            f"upper={micro // 1000000}.{micro % 1000000:06d}",
            flush=True,
        )
        return
    lower = 1 + force**2 / (grad + flux)
    assert lower.is_finite()
    micro = int((lower.lower() * 10**6).floor().unique_fmpz())
    print(
        f"{file} K={k} p={p} refine={refine} primal={nu:.10f} "
        f"cert={micro // 1000000}.{micro % 1000000:06d} arb={lower.str(18)}",
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("flow")
    p.add_argument("k", type=int)
    p.add_argument("p", type=int)
    p.add_argument("refine", type=int, default=1, nargs="?")
    p.add_argument("--bits", type=int, default=192)
    p.add_argument("--upper", action="store_true")
    args = p.parse_args()
    certificate(args.flow, args.k, args.p, args.refine, args.bits, args.upper)
