"""R2 check of the m-point Hessian theory at m = 3 (mpmath, finite differences, alpha = 1.2).

Period lattice L0 = {x in Lambda : k0.x in Z}, k0 = (1/3, 0, 0) (integer units), index 3 in Lambda;
basis (3,1,1), (0,2,0), (0,0,2) (times s); points x_j = j s (1,1,1), j = 0, 1, 2 (one per coset).
Chart: L = exp(eps(t)) L0, x_j = exp(eps(t)) x_j0 + u_j, u_1 = 0 (5 + 6 = 11 parameters).
Prediction: H = H_strain (R1) (+) 2 Re sum_{k in {k0, 2k0}} J_k^* D(k) J_k,  J_k = (1/3)[e^{-2pi i k.x_2} I, e^{-2pi i k.x_3} I],
with D(k) the textbook dynamical matrix (r2_check.dyn_matrix).
"""
import importlib.util
import mpmath as mp
spec = importlib.util.spec_from_file_location('r2', 'r2_check.py'); r2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(r2)
mp.mp.dps = 30
S = r2.S
B0 = mp.matrix([[3, 1, 1], [0, 2, 0], [0, 0, 2]]).T * S
assert abs(abs(mp.det(B0 / S)) - 12) < 1e-20
xs0 = [mp.matrix([0, 0, 0]), mp.matrix([1, 1, 1]) * S, mp.matrix([2, 2, 2]) * S]
sets = r2.EwaldSets(B0, xs0)

def E(theta):
    t = theta[:5]
    eps = mp.zeros(3, 3)
    for a in range(5):
        eps += t[a] * r2.EB[a]
    M = r2.expm_sym(eps)
    xs = [M * xs0[0], M * xs0[1] + mp.matrix(theta[5:8]), M * xs0[2] + mp.matrix(theta[8:11])]
    return r2.ewald_energy(M * B0, xs, sets)

n = 11; h = mp.mpf('1e-8'); z = [mp.mpf(0)] * n
E0 = E(z)
print("E0 =", mp.nstr(E0, 25), flush=True)
cache = {}
def Ev(*pairs):
    key = tuple(sorted(pairs))
    if key not in cache:
        th = list(z)
        for i, sgn in pairs:
            th[i] += sgn * h
        cache[key] = E(th)
    return cache[key]
H = mp.zeros(n, n)
for i in range(n):
    H[i, i] = (Ev((i, 1)) - 2 * E0 + Ev((i, -1))) / h ** 2
    for j in range(i):
        v = (Ev((i, 1), (j, 1)) - Ev((i, 1), (j, -1)) - Ev((i, -1), (j, 1)) + Ev((i, -1), (j, -1))) / (4 * h * h)
        H[i, j] = v; H[j, i] = v
    print("row", i, "done", flush=True)

Bbcc = mp.matrix([[-1, 1, 1], [1, -1, 1], [1, 1, -1]]).T * S
pred = mp.zeros(6, 6)
for kk in (1, 2):
    kint = mp.matrix([mp.mpf(kk) / 3, 0, 0])
    D = r2.dyn_matrix(Bbcc, 2 * mp.pi * kint / S)
    ph = [mp.exp(-2j * mp.pi * (kint.T * mp.matrix([j, j, j]))[0]) for j in (1, 2)]
    for a in range(2):
        for b in range(2):
            c = mp.re(mp.conj(ph[a]) * ph[b]) * 2 / 9
            for i in range(3):
                for j in range(3):
                    pred[3 * a + i, 3 * b + j] += c * D[i, j]
du = max(abs(H[5 + i, 5 + j] - pred[i, j]) for i in range(6) for j in range(6))
dtu = max(abs(H[a, 5 + i]) for a in range(5) for i in range(6))
print("max |H_uu(FD) - predicted Bloch form| =", mp.nstr(du, 5))
print("max |H_tu(FD)| =", mp.nstr(dtu, 5))
print("strain block eigenvalues:", [mp.nstr(e, 13) for e in mp.eigsy(H[0:5, 0:5])[0]])
print("H_uu eigenvalues (FD):", [mp.nstr(e, 13) for e in mp.eigsy(H[5:11, 5:11])[0]])
print("D(k0) eigenvalues:", [mp.nstr(e, 13) for e in mp.eigsy(r2.dyn_matrix(Bbcc, 2 * mp.pi * mp.matrix([mp.mpf(1) / 3, 0, 0]) / S))[0]])
