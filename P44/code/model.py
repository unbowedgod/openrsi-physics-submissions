"""Float64 model: phase-only global pulse, M equal segments, |Omega|=1.
Single two-level atom at coupling alpha: H = alpha/2 [[0, e^{i phi}],[e^{-i phi}, 0]].
F(phi,T) = 11 real equations whose zero is an exact, first-order amplitude-robust CZ (up to single-qubit Z phase):
  at alpha=1 and alpha=sqrt2: Re p, Im p, Im(conj(h) h'), Re p', Im p'   (h=<0|U|0>, p=<1|U|0>, ' = d/dalpha)
  phase: Im( h(sqrt2) * conj(h(1))^2 ) = 0   (sign of the real part checked separately: must be < 0)."""
import numpy as np, math
S2 = math.sqrt(2.0)

def prop(phi, T, alpha):
    M = len(phi); dt = T/M
    c, s = math.cos(alpha*dt/2), math.sin(alpha*dt/2)
    dc, ds = -dt/2*s, dt/2*c
    e = np.exp(1j*phi); ec = np.conj(e)
    h, p, hd, pd = 1+0j, 0j, 0j, 0j
    for k in range(M):
        h, p, hd, pd = (c*h - 1j*s*e[k]*p, -1j*s*ec[k]*h + c*p,
                        c*hd - 1j*s*e[k]*pd + dc*h - 1j*ds*e[k]*p,
                        -1j*s*ec[k]*hd + c*pd - 1j*ds*ec[k]*h + dc*p)
    return h, p, hd, pd

def F(phi, T):
    out = []
    hs = []
    for a in (1.0, S2):
        h, p, hd, pd = prop(phi, T, a)
        hs.append(h)
        out += [p.real, p.imag, (np.conj(h)*hd).imag, pd.real, pd.imag]
    out.append((hs[1]*np.conj(hs[0])**2).imag)
    return np.array(out), hs

def load_txt(path):
    L = [l.split() for l in open(path) if l.strip()]
    T = float(L[0][0]); rows = L[1:]
    phi = np.array([float(r[-1]) for r in rows])
    return T, phi
