"""P73 R1: minimise Rydberg exposure of the global bit-flipped CCZ (perfect blockade).

Model (Titov proof.md / task statement): sectors k=1,2,3, H_k(t) = (sqrt(k)/2)(u|r><g| + h.c.),
|u|<=1, start (g,r)=(1,0). Target g(T)=(z,-z^2,z^3), r(T)=0. Exposure
J = int (3|r1|^2+3|r2|^2+|r3|^2)/8 dt  (time in units 1/Omega_max).
Piecewise-constant u_j = a_j exp(i phi_j) on N equal steps of length T/N; exact 2x2 propagation
and exact closed-form step exposure.
usage: python opt.py N seed [amp]
"""
import sys, json, time
import numpy as np
import jax, jax.numpy as jnp
from scipy.optimize import minimize
jax.config.update("jax_enable_x64", True)

import os
CZ = os.environ.get("MODE") == "cz"
W = jnp.array([1/2, 1/4]) if CZ else jnp.array([3/8, 3/8, 1/8])
SK = jnp.sqrt(jnp.array([1., 2.])) if CZ else jnp.sqrt(jnp.array([1., 2., 3.]))
NS = 2 if CZ else 3


def step(state, u, tau):
    """state: (3,2) complex [g,r] per sector; u complex drive; returns new state, exposure of step."""
    a = jnp.abs(u) + 1e-300
    n = u / a                                      # unit phase
    Om = a * SK                                    # Rabi per sector
    g, r = state[:, 0], state[:, 1]
    # H = (Om/2)(n |r><g| + conj(n)|g><r|) => H = (Om/2) S, S^2=1, U=cos(Om t/2) - i sin(Om t/2) S
    Sg = jnp.conj(n) * r                            # (S psi)_g
    Sr = n * g                                      # (S psi)_r
    th = Om * tau
    c, s = jnp.cos(th / 2), jnp.sin(th / 2)
    g2 = c * g - 1j * s * Sg
    r2 = c * r - 1j * s * Sr
    # |r(t)|^2 = cos^2 |r|^2 + sin^2 |Sr|^2 + 2 sin cos Im(conj(r)*Sr)... derive: r(t)=c r - i s Sr
    # |r(t)|^2 = c^2|r|^2 + s^2|Sr|^2 + c s * 2*Re(conj(r)*(-i Sr)) = ... + 2cs*Im(conj(r)Sr)
    A = jnp.abs(r) ** 2
    B = jnp.abs(Sr) ** 2
    C = jnp.imag(jnp.conj(r) * Sr)
    Ic2 = tau / 2 + jnp.sin(th) / (2 * Om)
    Is2 = tau / 2 - jnp.sin(th) / (2 * Om)
    Ics = (1 - jnp.cos(th)) / (2 * Om)             # int c s = int sin(Om t)/2
    expo = A * Ic2 + B * Is2 + 2 * C * Ics
    return jnp.stack([g2, r2], axis=1), jnp.sum(W * expo)


def run(x, N, amp):
    T = x[0]
    phi = x[1:N + 1]
    a = jnp.clip(x[N + 1:2 * N + 1], 1e-9, 1.0) if amp else jnp.ones(N)
    u = a * jnp.exp(1j * phi)
    tau = T / N
    st0 = jnp.zeros((NS, 2), complex).at[:, 0].set(1.0)

    def body(st, uj):
        st2, e = step(st, uj, tau)
        return st2, e
    st, es = jax.lax.scan(body, st0, u)
    return st, jnp.sum(es)


def make(N, amp):
    def J(x):
        return run(x, N, amp)[1]

    def res(x):
        st, _ = run(x, N, amp)
        g = st[:, 0]
        z = jnp.exp(1j * x[-1])
        rr = jnp.stack([g[0] - z, g[1] + z ** 2] + ([] if CZ else [g[2] - z ** 3]))
        return jnp.concatenate([jnp.real(rr), jnp.imag(rr)])
    return jax.jit(J), jax.jit(jax.grad(J)), jax.jit(res), jax.jit(jax.jacfwd(res))


def solve(N, seed, amp=False, x0=None, maxiter=3000):
    rng = np.random.default_rng(seed)
    J, dJ, R, dR = make(N, amp)
    if x0 is None:
        T0 = rng.uniform(9, 16)
        # smooth random phase: few harmonics
        t = (np.arange(N) + 0.5) / N - 0.5
        phi = sum(rng.normal(0, 2.0 / (m + 1)) * np.cos(np.pi * m * t + rng.uniform(0, 2 * np.pi)) for m in range(6))
        phi += rng.normal(0, 1) * 20 * t ** 2
        x0 = np.concatenate([[T0], phi, np.ones(N) * 0.999 if amp else [], [rng.uniform(0, 2 * np.pi)]])
    bounds = [(0.5, 40)] + [(None, None)] * N + ([(0.0, 1.0)] * N if amp else []) + [(None, None)]
    cons = {"type": "eq", "fun": lambda x: np.asarray(R(x)), "jac": lambda x: np.asarray(dR(x))}
    r = minimize(lambda x: float(J(x)), x0, jac=lambda x: np.asarray(dJ(x)), constraints=[cons],
                 bounds=bounds, method="SLSQP", options={"maxiter": maxiter, "ftol": 1e-14})
    x = r.x
    return x, float(J(x)), float(np.max(np.abs(R(x)))), r


if __name__ == "__main__":
    N = int(sys.argv[1]); seed = int(sys.argv[2]); amp = len(sys.argv) > 3 and sys.argv[3] == "amp"
    t0 = time.time()
    x, Jv, rv, r = solve(N, seed, amp)
    print(json.dumps({"N": N, "seed": seed, "amp": amp, "J": Jv, "res": rv, "T": float(x[0]),
                      "msg": r.message, "sec": round(time.time() - t0, 1)}))
    np.save(f"runs/x_N{N}_s{seed}{'_amp' if amp else ''}.npy", x)
