"""Antisymmetric phase-only pulses: phi_{N-1-j} = -phi_j, |u|=1. x = [T, phi_0..phi_{N/2-1}, theta].
usage: python optsym.py N seed0 nseeds [init.npy]"""
import sys, json, time
import numpy as np, jax, jax.numpy as jnp
from scipy.optimize import minimize
import opt


def full(x, N):
    h = x[1:N // 2 + 1]
    return jnp.concatenate([jnp.array([x[0]]), h, -h[::-1], jnp.array([x[-1]])])


def make(N):
    J0, _, R0, _ = opt.make(N, False)
    J = lambda x: opt.run(full(x, N), N, False)[1]

    def R(x):
        st, _ = opt.run(full(x, N), N, False)
        g, r = st[:, 0], st[:, 1]
        z2 = g[1] * jnp.conj(g[0]) ** 2; z3 = g[2] * jnp.conj(g[0]) ** 3
        return jnp.concatenate([jnp.imag(r), jnp.angle(jnp.stack([-z2, z3]))[:, None].ravel()])
    return jax.jit(J), jax.jit(jax.grad(J)), jax.jit(R), jax.jit(jax.jacfwd(R))


_cache = {}


def solve(N, x0, maxiter=20000):
    if N not in _cache:
        _cache[N] = make(N)
    J, dJ, R, dR = _cache[N]
    cons = {"type": "eq", "fun": lambda x: np.asarray(R(x)), "jac": lambda x: np.asarray(dR(x))}
    bounds = [(0.5, 40)] + [(None, None)] * (N // 2) + [(None, None)]
    r = minimize(lambda x: float(J(x)), x0, jac=lambda x: np.asarray(dJ(x)), constraints=[cons],
                 bounds=bounds, method="SLSQP", options={"maxiter": maxiter, "ftol": 1e-15})
    return r.x, float(J(r.x)), endres(r.x, N), r


def endres(x, N):
    """true endpoint error: max |g - (z,-z^2,z^3)| with z=g1/|g1| plus max|r|."""
    st, _ = opt.run(full(jnp.array(x), N), N, False)
    g = np.array(st[:, 0]); r = np.array(st[:, 1]); z = g[0] / abs(g[0])
    return float(max(np.max(np.abs(g - np.array([z, -z**2, z**3]))), np.max(np.abs(r))))


def rand_x0(N, rng):
    T = rng.uniform(10, 16)
    t = (np.arange(N // 2) + 0.5) / N - 0.5          # in [-0.5,0)
    phi = rng.normal(0, 1.5) * T * t                   # detuning (odd)
    for m in range(1, 6):
        phi += rng.normal(0, 3.0 / m) * np.sin(2 * np.pi * m * t * rng.uniform(0.75, 1.25))
    if rng.random() < 0.5:                             # optional phase kink
        k = rng.integers(0, N // 2)
        phi[k:] += rng.normal(0, 1.0)
    return np.concatenate([[T], phi, [rng.uniform(0, 2 * np.pi)]])


def lift(x, N):
    """theta consistent with the trajectory for a given x (helps SLSQP start)."""
    st, _ = opt.run(full(jnp.array(x), N), N, False)
    x = np.array(x); x[-1] = float(np.angle(st[0, 0])); return x


if __name__ == "__main__":
    N = int(sys.argv[1]); s0 = int(sys.argv[2]); ns = int(sys.argv[3])
    best = None
    for s in range(s0, s0 + ns):
        rng = np.random.default_rng(s)
        x0 = lift(rand_x0(N, rng), N)
        t0 = time.time()
        x, Jv, rv, r = solve(N, x0, maxiter=int(sys.argv[4]) if len(sys.argv) > 4 else 4000)
        print(json.dumps({"seed": s, "J": Jv, "res": rv, "T": float(x[0]), "sec": round(time.time() - t0, 1)}), flush=True)
        if rv < 1e-9 and (best is None or Jv < best[0]):
            best = (Jv, s); np.save(f"runs/sym_N{N}_{s0}.npy", x)
    print("BEST", best, flush=True)
