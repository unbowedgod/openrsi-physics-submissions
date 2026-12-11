"""R2 red-team: independent two-atom simulation (no use of the alpha-reduction).
Basis per atom {0,1,r}; perfect blockade removes |rr>; 8 states. Global drive Omega=e^{i phi(t)}, independent amplitude
errors (1+eps1), (1+eps2): H = sum_k (1+eps_k) (Omega/2 |1><r|_k + h.c.). Integrators: (a) scipy expm per segment,
(b) DOP853 ODE (rtol=atol=1e-13) per segment. Reports CZ infidelity (single-qubit Z phase theta fitted) and
first-order error derivatives (central differences, Richardson-extrapolated) of all final states."""
import sys, json, math, numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp
lv = ['0', '1', 'r']
basis = [a+b for a in lv for b in lv if a+b != 'rr']
idx = {s: i for i, s in enumerate(basis)}
def ops(eps1, eps2):
    A = np.zeros((8, 8), complex)  # coefficient of Omega (raising 1->r carries conj? we set <1|H|r> = Omega/2)
    for s in basis:
        for k, ek in ((0, eps1), (1, eps2)):
            if s[k] == 'r':
                t = s[:k]+'1'+s[k+1:]
                if t in idx: A[idx[t], idx[s]] += (1+ek)/2   # <..1..|H|..r..> = (1+e)Omega/2
    return A
def H(phi, A):
    e = np.exp(1j*phi); return e*A + np.conj(e)*A.conj().T
comp = [idx[s] for s in ('00', '01', '10', '11')]
def final(phi, T, eps1, eps2, method):
    M = len(phi); dt = T/M; A = ops(eps1, eps2)
    U = np.eye(8, dtype=complex)[:, comp]
    for k in range(M):
        Hk = H(phi[k], A)
        if method == 'expm':
            U = expm(-1j*Hk*dt) @ U
        else:
            f = lambda t, y: (-1j*(Hk @ y.reshape(8, 4))).ravel()
            U = solve_ivp(f, (0, dt), U.ravel(), method='DOP853', rtol=1e-13, atol=1e-13).y[:, -1].reshape(8, 4)
    return U
def report(phi, T, method):
    U = final(phi, T, 0, 0, method)
    Uc = U[comp, :]
    th = np.angle(Uc[1, 1]/Uc[0, 0])
    V = np.diag([1, np.exp(1j*th), np.exp(1j*th), -np.exp(2j*th)])*Uc[0, 0]
    tr = np.trace(V.conj().T @ Uc)
    Fid = (abs(tr)**2 + np.trace(Uc.conj().T @ Uc).real)/20
    ryd = [i for i in range(8) if i not in comp]
    out = {'method': method, 'infidelity': 1-Fid, 'theta/pi': th/math.pi,
           'max|U_comp - CZ_theta|': float(np.abs(Uc - V).max()), 'max_rydberg_amp': float(np.abs(U[ryd, :]).max())}
    for name, sel in (('d/deps1', (1, 0)), ('d/deps2', (0, 1))):
        ds = []
        for dl in (2e-3, 1e-3):
            Up = final(phi, T, sel[0]*dl, sel[1]*dl, method); Um = final(phi, T, -sel[0]*dl, -sel[1]*dl, method)
            ds.append((Up-Um)/(2*dl))
        D = (4*ds[1]-ds[0])/3   # Richardson: removes O(dl^2)
        out[name+'_maxnorm'] = float(np.linalg.norm(D, axis=0).max())
        out[name+'_raw_dl1e-3'] = float(np.linalg.norm(ds[1], axis=0).max())
    return out
if __name__ == '__main__':
    d = json.load(open(sys.argv[1])); phi = np.array(d['phi']); T = float(d['T'])
    for m in sys.argv[2:]:
        print(json.dumps({'file': sys.argv[1], 'M': len(phi), 'T': T, **report(phi, T, m)}), flush=True)
