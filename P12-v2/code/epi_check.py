"""R2 cross-check: evaluate the published Epi 40-qubit record states (BakeLab/Epi-results) with our
evaluator.  Their vectors are Dicke amplitudes in the ORIGINAL frame's Z basis; ours use the Y basis,
so rotate with the symmetric power of the 2x2 overlap matrix W_{ij} = <y_i|z_j>.
usage: epi_check.py file.json"""
import sys, json, numpy as np
from math import comb
from fractions import Fraction
from scipy.optimize import brentq
from symopt import Kernel
from symcap import channel_params

def sym_power(W, n, dps=60):
    """high-precision version (mpmath), returned as complex128"""
    import mpmath as mp
    mp.mp.dps = dps
    Wm = [[mp.mpc(complex(W[i, j]).real, complex(W[i, j]).imag) for j in range(2)] for i in range(2)]
    # exact entries for the Y/Z overlap are +-1/sqrt2, +-i/sqrt2: snap to exact values
    for i in range(2):
        for j in range(2):
            z = Wm[i][j]; s2 = 1 / mp.sqrt(2)
            Wm[i][j] = mp.mpc(mp.nint(z.real * mp.sqrt(2)) * s2, mp.nint(z.imag * mp.sqrt(2)) * s2)
    S = np.zeros((n + 1, n + 1), complex)
    for a in range(n + 1):
        for b in range(n + 1):
            tot = mp.mpc(0)
            for j in range(max(0, a + b - n), min(a, b) + 1):
                m = comb(n, j) * comb(n - j, a - j) * comb(n - a, b - j)
                tot += m * Wm[0][0] ** (n - a - b + j) * Wm[1][0] ** (a - j) * Wm[0][1] ** (b - j) * Wm[1][1] ** j
            S[a, b] = complex(tot / mp.sqrt(comb(n, a) * comb(n, b)))
    return S

def sym_power_float(W, n):
    """S_n(W)_{ab} = <D_a| W^{(x)n} |D_b> for a 2x2 complex matrix W."""
    S = np.zeros((n + 1, n + 1), complex)
    for a in range(n + 1):
        for b in range(n + 1):
            tot = 0j
            for j in range(max(0, a + b - n), min(a, b) + 1):
                m = comb(n, j) * comb(n - j, a - j) * comb(n - a, b - j)   # multinomial n!/(j!(a-j)!(b-j)!(n-a-b+j)!)
                tot += m * W[0, 0] ** (n - a - b + j) * W[1, 0] ** (a - j) * W[0, 1] ** (b - j) * W[1, 1] ** j
            S[a, b] = tot / float(comb(n, a) * comb(n, b)) ** 0.5
    return S

def ic_complex(M, r, s, vs, K):
    kern = Kernel(M, r, s, K)
    tot = 0.0
    for N, mult, Kn, Lidx in kern.sectors:
        X = {}
        for i in range(2):
            for j in range(2):
                X[(i, j)] = np.einsum("abk,k,abk->ab", Kn, vs[i], np.conj(vs[j])[Lidx], optimize=True)
        XB = X[(0, 0)] + X[(1, 1)]
        Y = np.block([[X[(0, 0)], X[(0, 1)]], [X[(1, 0)], X[(1, 1)]]])
        def S(A):
            e = np.linalg.eigvalsh(0.5 * (A + A.conj().T)); e = e[e > 1e-300]
            return -np.sum(e * np.log2(e))
        tot += mult * (S(XB) - S(Y))
    return tot

if __name__ == "__main__":
    d = json.load(open(sys.argv[1]))
    kind = {"xz": "bb84", "two-pauli": "twopauli", "two_pauli": "twopauli", "2pauli": "twopauli"}.get(d["channel"], d["channel"])
    n = d["n"]; p = float(Fraction(d["p"]))
    V = np.array(d["V_re"]) + 1j * np.array(d["V_im"])
    Z = np.sum(np.abs(V) ** 2); V = V / np.sqrt(Z)
    Yop = np.array([[0, -1j], [1j, 0]])
    w, ev = np.linalg.eigh(Yop); yb = ev[:, ::-1]          # |+i>, |-i>
    W = yb.conj().T                                         # W_{ij} = <y_i|z_j>
    Sw = sym_power(W, n)
    vs = [Sw @ V[0], Sw @ V[1]]
    K = n
    for qq in [p - 1e-4, p, p + 1e-4]:
        r, s = channel_params(kind, qq)
        print(kind, n, f"q={qq:.7f}", "Ic =", ic_complex(n, r, s, vs, K))
    f = lambda qq: ic_complex(n, *channel_params(kind, qq), vs, K)
    print("threshold of their state (our evaluator):", brentq(f, p - 2e-3, p + 2e-3, xtol=1e-10))
