"""Brute-force 2^M check of symcap.coherent_info (small M), in the ORIGINAL channel frames."""
import sys, numpy as np
from math import comb
from itertools import product
sys.path.insert(0, __file__.rsplit("\\", 1)[0].rsplit("/", 1)[0])
from symcap import coherent_info, channel_params

I2 = np.eye(2); X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1])

def dicke(M, amps, basis):
    """symmetric state sum_k amps[k] |D_k> with |0>,|1> = columns of basis"""
    v = np.zeros(2 ** M, complex)
    b0, b1 = basis[:, 0], basis[:, 1]
    for bits in product([0, 1], repeat=M):
        k = sum(bits)
        if k < len(amps) and amps[k] != 0:
            t = np.array([1.0 + 0j])
            for x in bits:
                t = np.kron(t, b1 if x else b0)
            v += amps[k] / np.sqrt(comb(M, k)) * t
    return v

def apply_channel(rho, M, probs):
    ops = [I2, X, Y, Z]
    for q in range(M):
        new = np.zeros_like(rho)
        for p, P in zip(probs, ops):
            if p == 0: continue
            U = np.kron(np.kron(np.eye(2 ** q), P), np.eye(2 ** (M - q - 1)))
            if rho.shape[0] > 2 ** M:  # RB: identity on R
                U = np.kron(np.eye(rho.shape[0] // 2 ** M), U)
            new += p * U @ rho @ U.conj().T
        rho = new
    return rho

def S(rho):
    e = np.linalg.eigvalsh((rho + rho.conj().T) / 2); e = e[e > 1e-15]
    return -float(np.sum(e * np.log2(e)))

rng = np.random.default_rng(1)
for kind in ["bb84", "twopauli"]:
    for M in [3, 4, 5, 6]:
        q = 0.07 + 0.03 * rng.random()
        if kind == "bb84":
            probs = [(1 - q) ** 2, q * (1 - q), q * q, q * (1 - q)]   # original frame
        else:
            probs = [1 - 2 * q, q, 0, q]
        # random orthonormal real Dicke vectors
        A = rng.standard_normal((M + 1, 2)); Qm, _ = np.linalg.qr(A)
        psis = [Qm[:, 0], Qm[:, 1]]; w = [0.37, 0.63]
        # original frame: the pole axis is Y (relabelled to Z), so Dicke states are in the Y eigenbasis
        yb = np.linalg.eigh(Y)[1][:, ::-1]   # columns: +1 eigvec, -1 eigvec
        v = [dicke(M, p, yb) for p in psis]
        phi = np.sqrt(w[0]) * np.kron([1, 0], v[0]) + np.sqrt(w[1]) * np.kron([0, 1], v[1])
        rhoRA = np.outer(phi, phi.conj())
        rhoA = w[0] * np.outer(v[0], v[0].conj()) + w[1] * np.outer(v[1], v[1].conj())
        Ic_brute = S(apply_channel(rhoA, M, probs)) - S(apply_channel(rhoRA, M, probs))
        r, s = channel_params(kind, q)
        Ic_sym, tr = coherent_info(M, r, s, psis, w, return_trace=True)
        print(kind, M, round(q, 5), Ic_brute, Ic_sym, "trace", tr, "diff", abs(Ic_brute - Ic_sym))
        assert abs(Ic_brute - Ic_sym) < 1e-9 and abs(tr - 1) < 1e-12
print("brute-force check OK")
