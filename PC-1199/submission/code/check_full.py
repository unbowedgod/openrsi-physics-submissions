"""Cross-check: full 4^t transfer matrix (no symmetry reduction, independent construction) vs blocks.
Independent choices: bit 1 = spin UP, factor order W = exp(-i hbar M_z) U exp(-i pi/4 M_x) (similar),
Kronecker-built kick, scipy expm-free closed forms."""
import sys
import numpy as np


def full_T(t, sigma, hbar):
    sx = np.array([[0, 1], [1, 0]], complex)
    k1 = (np.eye(2) - 1j * sx) / np.sqrt(2)
    K = np.array([[1.0 + 0j]])
    for _ in range(t):
        K = np.kron(K, k1)
    N = 1 << t
    s = np.arange(N)
    bits = (s[:, None] >> np.arange(t)[None, :]) & 1
    spins = 2 * bits - 1                                   # bit 1 = up here
    m = spins.sum(1)
    zz = (spins * np.roll(spins, -1, axis=1)).sum(1) if t > 1 else np.ones(N, int)
    U = np.exp(1j * np.pi / 4 * (zz - t))
    F = np.exp(-1j * hbar * m)
    W = (F * U)[:, None] * K                               # W = F U K
    O = np.exp(-0.5 * sigma ** 2 * (m[:, None] - m[None, :]) ** 2).ravel()
    T = np.kron(W, W.conj()) * O[None, :]
    return T


if __name__ == "__main__":
    t = int(sys.argv[1]); sigma = float(sys.argv[2]); hbar = float(sys.argv[3])
    T = full_T(t, sigma, hbar)
    lam = np.linalg.eigvals(T)
    a = np.abs(lam)
    p1 = np.sum(np.abs(lam - 1) < 1e-7); m1 = np.sum(np.abs(lam + 1) < 1e-7)
    rest = a[(np.abs(lam - 1) >= 1e-7) & (np.abs(lam + 1) >= 1e-7)]
    print("t=%d sigma=%g hbar=%g dim=%d  #(+1)=%d #(-1)=%d  max|lam|(rest)=%.12f gap=%.12f  max|lam| all=%.15f"
          % (t, sigma, hbar, T.shape[0], p1, m1, rest.max(), 1 - rest.max(), a.max()))
