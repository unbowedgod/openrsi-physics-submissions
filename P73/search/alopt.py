"""Augmented Lagrangian + L-BFGS for large-N antisymmetric pulses (same family/residuals as optsym).
usage: python alopt.py in.npy N out.npy"""
import sys, numpy as np, jax, jax.numpy as jnp
from scipy.optimize import minimize
import optsym


def al_solve(N, x0, outer=30, mu=1e3):
    J, dJ, R, dR = optsym.make(N)
    lam = np.zeros(5)

    @jax.jit
    def L(x, lam, mu):
        r = R(x)
        return J(x) + jnp.dot(lam, r) + 0.5 * mu * jnp.dot(r, r)
    gL = jax.jit(jax.grad(L))
    x = np.array(x0)
    for it in range(outer):
        res = minimize(lambda v: float(L(v, lam, mu)), x, jac=lambda v: np.asarray(gL(v, lam, mu)),
                       method="L-BFGS-B", options={"maxiter": 20000, "maxcor": 50, "ftol": 1e-16, "gtol": 1e-11})
        x = res.x
        r = np.asarray(R(x))
        lam = lam + mu * r
        print(it, "J=%.12f" % float(J(x)), "|R|=%.2e" % np.max(np.abs(r)), "T=%.6f" % x[0], flush=True)
        if np.max(np.abs(r)) < 1e-11:
            break
        mu = min(mu * 3, 1e8)
    return x


if __name__ == "__main__":
    x = np.load(sys.argv[1]); N = int(sys.argv[2])
    N0 = 2 * (len(x) - 2)
    t0 = (np.arange(N0 // 2) + 0.5) / N0 - 0.5; t = (np.arange(N // 2) + 0.5) / N - 0.5
    h = x[1:N0 // 2 + 1]
    # exact repetition keeps the same pulse when N is a multiple of N0; else interpolate unwrapped phases
    hN = np.repeat(h, N // N0) if N % N0 == 0 else np.interp(t, t0, np.unwrap(h))
    x0 = np.concatenate([[x[0]], hN, [x[-1]]])
    x1 = al_solve(N, x0)
    np.save(sys.argv[3].replace(".npy", "_al.npy"), x1)
    if len(sys.argv) > 4 and sys.argv[4] == "nopolish":
        raise SystemExit
    # polish with SLSQP (exact constraints)
    x2, Jv, rv, r = optsym.solve(N, x1, maxiter=2000)
    print("final N", N, "J=%.12f" % Jv, "endres=%.2e" % rv, "T=%.9f" % x2[0], r.message, flush=True)
    np.save(sys.argv[3], x2)
