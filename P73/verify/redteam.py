"""R2 independent check in the full 3-atom space (no symmetric-sector reduction).
Each atom: |0>,|1>,|r>; global drive H = sum_i (1/2)(u |r><1|_i + h.c.), states with >=2 Rydberg atoms removed
(perfect blockade). Time unit 1/Omega_max. Reads pulse.json, uses the centre p0 (floats), N steps.
Reports: gate on the 8 computational states vs diag(1,z,z,z,-z^2,-z^2,-z^2,z^3) (z fitted), leakage,
and the exposure = (1/8) sum_inputs int P_Rydberg dt by composite Simpson quadrature inside each step.
usage: python redteam.py pulse.json [sub=64]"""
import sys, json, itertools
import numpy as np
from scipy.linalg import expm, eigh

d = json.load(open(sys.argv[1])); sub = int(sys.argv[2]) if len(sys.argv) > 2 else 64
N, D = d["N"], d["D"]
q = np.array([int(v) for v in d["q"]], dtype=float) / 10 ** D
q = np.concatenate([q, -q[::-1]])
S, a, b, c, dd = [float(v) for v in d["p0"]]
t = (2 * np.arange(N) + 1 - N) / (2 * N)
theta = q + a * t + b * np.sign(t) + c * np.sin(2 * np.pi * t) + dd * np.sin(4 * np.pi * t)

states = [s for s in itertools.product((0, 1, 2), repeat=3) if sum(x == 2 for x in s) <= 1]
idx = {s: i for i, s in enumerate(states)}
dim = len(states)
Hp = np.zeros((dim, dim), complex)          # part multiplying u: |..r..><..1..|
for s in states:
    for i in range(3):
        if s[i] == 1:
            s2 = list(s); s2[i] = 2; s2 = tuple(s2)
            if s2 in idx:
                Hp[idx[s2], idx[s]] += 0.5
Pr = np.diag([1.0 if 2 in s else 0.0 for s in states])
comp = [idx[s] for s in itertools.product((0, 1), repeat=3)]
wts = [sum(s) for s in itertools.product((0, 1), repeat=3)]

tau = S / N
U = np.eye(dim, dtype=complex)
psi = np.eye(dim, dtype=complex)[:, comp]   # 8 input columns
expo = 0.0
hs = np.linspace(0, tau, sub + 1)
sw = np.ones(sub + 1); sw[1:-1:2] = 4; sw[2:-1:2] = 2; sw *= (tau / sub) / 3
for j in range(N):
    u = np.exp(1j * theta[j])
    H = u * Hp + np.conj(u) * Hp.T
    ev, V = eigh(H)
    c0 = V.conj().T @ psi
    pops = [np.sum(np.abs(Pr @ (V @ (np.exp(-1j * ev * h)[:, None] * c0))) ** 2) for h in hs]
    expo += float(np.dot(sw, pops)) / 8
    psi = V @ (np.exp(-1j * ev * tau)[:, None] * c0)

G = psi[comp, :]                             # 8x8 computational block
diag = np.diag(G)
z = diag[1] / abs(diag[1])
target = np.array([z ** w * (-1 if w == 2 else 1) for w in wts])
target[0] = 1
off = np.max(np.abs(G - np.diag(np.diag(G))))
leak = 1 - np.min(np.sum(np.abs(G) ** 2, axis=0))
F = abs(np.vdot(target, diag) / 8) ** 2
print(json.dumps({"N": N, "S": S, "exposure_full_space_simpson": expo, "max_diag_error": float(np.max(np.abs(diag - target))),
                  "max_offdiag": float(off), "max_leakage": float(leak), "avg_fid_proxy_|tr(T^dag G)/8|^2": float(F),
                  "z": [float(z.real), float(z.imag)]}, indent=1))
