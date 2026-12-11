"""Export a witness (our Y-basis Dicke format) as Z-basis Dicke amplitudes in the ORIGINAL channel frame,
in the same layout as the Epi record files (V_re, V_im, n, p, channel).  Float conversion (for interop),
the exact witness is the Y-basis JSON.  usage: to_zbasis.py witness.json out.json"""
import sys, json, numpy as np
from fractions import Fraction
from epi_check import sym_power

w = json.load(open(sys.argv[1]))
n = int(w["n"])
V = np.zeros((2, n + 1), complex)
for i, vec in enumerate(w["vectors"]):
    V[i, : len(vec)] = [float(Fraction(x)) for x in vec]
V /= np.sqrt(np.sum(np.abs(V) ** 2))
Yop = np.array([[0, -1j], [1j, 0]])
_, ev = np.linalg.eigh(Yop); yb = ev[:, ::-1]
Sw = sym_power(yb.conj().T, n)          # maps Z-Dicke amplitudes to Y-Dicke amplitudes
Vz = (Sw.conj().T @ V.T).T
ch = {"bb84": "xz", "twopauli": "2pauli"}[w["channel"]]
json.dump({"channel": ch, "n": n, "p": w["q"], "basis": "computational Z-basis Dicke states |D_k>, k = Hamming weight, original channel frame; rho = sum_i |V_i><V_i| (normalised)",
           "V_re": Vz.real.tolist(), "V_im": Vz.imag.tolist()}, open(sys.argv[2], "w"))
print("wrote", sys.argv[2])
