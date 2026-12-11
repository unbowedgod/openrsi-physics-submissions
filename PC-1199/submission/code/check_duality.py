"""End-to-end check of the model: E|Tr U^t|^2 for the ORIGINAL periodic L-site kicked Ising chain, computed exactly
from the catalog's definition, against Tr(T^L) for the transfer matrix that the certificates use.

U = exp(-i b sum_j sigma^x_j) exp(-i sum_j [J sigma^z_j sigma^z_{j+1} + h_j sigma^z_j]),  h_j iid N(hbar, sigma^2).
As a function of each h_j, Tr U^t is a trigonometric polynomial with integer frequencies |k| <= t, so |Tr U^t|^2 has
frequencies |k_j| <= 2t. Sampling on the grid h_j = 2 pi m / N (N = 4t + 1) gives its Fourier coefficients c_k exactly
(up to rounding), and E exp(i k h) = exp(i k hbar - sigma^2 k^2 / 2), so
    E|Tr U^t|^2 = sum_k c_k prod_j exp(i k_j hbar - sigma^2 k_j^2 / 2)        (no sampling error).
Tr(T^L) is taken from check_full.full_T (full 4^t matrix) and from kim_cert's blocks (sum over D_t x D_t blocks).
Done for all four sign choices (J, b) = (+-pi/4, +-pi/4).
usage: python check_duality.py"""
import itertools
import numpy as np
from check_full import full_T


def sff_exact(t, L, J, b, sigma, hbar):
    N = 4 * t + 1
    dim = 1 << L
    s = np.arange(dim)
    spins = 1 - 2 * ((s[:, None] >> np.arange(L)[None, :]) & 1)          # +1 / -1, shape (dim, L)
    ising = (spins * np.roll(spins, -1, axis=1)).sum(axis=1)                # sum_j s_j s_{j+1} (periodic)
    k1 = np.array([[np.cos(b), -1j * np.sin(b)], [-1j * np.sin(b), np.cos(b)]])
    K = np.array([[1.0]])
    for _ in range(L):
        K = np.kron(K, k1)
    grid = 2 * np.pi * np.arange(N) / N
    F = np.empty((N,) * L)
    idx = np.array(list(itertools.product(range(N), repeat=L)))             # all grid points
    for start in range(0, len(idx), 4096):
        part = idx[start:start + 4096]
        h = grid[part]                                                      # (P, L)
        phase = np.exp(-1j * (J * ising[None, :] + h @ spins.T))            # (P, dim) diagonal of D(h)
        M = K[None, :, :] * phase[:, None, :]                               # U = K D(h)
        P = M.copy()
        for _ in range(t - 1):
            P = P @ M
        tr = np.trace(P, axis1=1, axis2=2)
        F[tuple(part.T)] = np.abs(tr) ** 2
    c = np.fft.fftn(F) / N ** L
    ks = np.fft.fftfreq(N, d=1.0 / N).round().astype(int)                   # signed frequencies
    phi = np.exp(1j * ks * hbar - sigma ** 2 * ks ** 2 / 2)
    tot = c
    for ax in range(L):
        shape = [1] * L; shape[ax] = N
        tot = tot * phi.reshape(shape)
    return tot.sum()


if __name__ == "__main__":
    sigma, hbar = 0.7, 0.3
    q = np.pi / 4
    worst = 0.0
    for t, Ls in ((1, (3, 4, 5)), (2, (3, 4, 5)), (3, (3, 4, 5)), (4, (3, 4))):
        T = full_T(t, sigma, hbar)
        Tm = T.copy()
        powers = {}
        for L in range(2, max(Ls) + 1):
            Tm = Tm @ T
            powers[L] = np.trace(Tm)
        for L in Ls:
            vals = [sff_exact(t, L, J, b, sigma, hbar) for J in (q, -q) for b in (q, -q)]
            dev = max(abs(v - powers[L]) for v in vals) / abs(powers[L])
            worst = max(worst, dev)
            print("t=%d L=%d  Tr T^L = %.12f   E|Tr U^t|^2 (J,b) = (+,+) %.12f (+,-) %.12f (-,+) %.12f (-,-) %.12f"
                  "   max rel dev %.1e" % (t, L, powers[L].real, *[v.real for v in vals], dev), flush=True)
    print("DUALITY CHECK max relative deviation %.2e -> %s" % (worst, "OK" if worst < 1e-9 else "FAIL"))
