"""Emergent bosonic channel (heuristic M -> infinity limit, Holstein-Primakoff about the pole):
phase-covariant Pauli channel with Bloch factors lam_perp, lam_z  ->  A_G o L_T with
   t^2 = lam_perp^2/lam_z,  y = (1-lam_perp^2)/(2 lam_z),  G = (2y+1+t^2)/2,  T = t^2/G.
(Depolarizing: reproduces G = (1+eta)/(2 eta), T = 2eta^2/(1+eta) of Ahmed et al.)
Used ONLY to design initial codes; certification is always at finite n with cert.py."""
import numpy as np
from math import lgamma, log
from scipy.optimize import minimize, brentq

def gauss_params(kind, q):
    a = 1 - 2 * q
    lz = a * a if kind == "bb84" else 1 - 4 * q
    t2 = a * a / lz; y = (1 - a * a) / (2 * lz)
    G = (2 * y + 1 + t2) / 2; T = t2 / G
    return T, G

class BosChannel:
    def __init__(self, T, G, Din, Dout):
        self.Din, self.Dout = Din, Dout
        # loss: |n> -> sum_l sqrt(C(n,l) T^(n-l) (1-T)^l) |n-l>   (Kraus index l)
        n = np.arange(Din)
        lg = lambda x: np.array([lgamma(v + 1) for v in np.atleast_1d(x)])
        self.loss = []  # list over l of vectors w_l[n] for n>=l (maps n -> n-l)
        for l in range(Din):
            nn = n[l:]
            w = np.exp(0.5 * (lg(nn) - lg(l) - lg(nn - l) + (nn - l) * log(T) + l * log(1 - T))) if T < 1 else (np.ones(len(nn)) if l == 0 else np.zeros(len(nn)))
            self.loss.append(w)
        # amplifier: |n> -> sum_l sqrt(C(n+l,l) G^-(n+1) (G-1)^l) |n+l>   (Kraus index l)
        self.amp = []
        m = np.arange(Din)
        for l in range(Dout):
            mm = m[m + l < Dout]
            w = np.exp(0.5 * (lg(mm + l) - lg(l) - lg(mm) - (mm + 1) * log(G) + l * (log(G - 1) - log(G))))
            self.amp.append(w)

    def apply(self, X):
        """X: Din x Din (complex/real) -> Dout x Dout"""
        Din, Dout = self.Din, self.Dout
        Y = np.zeros((Din, Din), X.dtype)
        for l, w in enumerate(self.loss):
            Y[: Din - l, : Din - l] += w[:, None] * X[l:, l:] * w[None, :]
        Z = np.zeros((Dout, Dout), X.dtype)
        for l, w in enumerate(self.amp):
            k = len(w)
            if k == 0: break
            Z[l:l + k, l:l + k] += w[:, None] * Y[:k, :k] * w[None, :]
        return Z

    def adjoint(self, H):
        Din, Dout = self.Din, self.Dout
        Y = np.zeros((Din, Din), H.dtype)
        for l, w in enumerate(self.amp):
            k = len(w)
            if k == 0: break
            Y[:k, :k] += w[:, None] * H[l:l + k, l:l + k] * w[None, :]
        X = np.zeros((Din, Din), H.dtype)
        for l, w in enumerate(self.loss):
            X[l:, l:] += w[:, None] * Y[: Din - l, : Din - l] * w[None, :]
        return X

def ic_grad(ch, vs, need_grad=True):
    n = len(vs)
    outs = {(i, j): ch.apply(np.outer(vs[i], vs[j])) for i in range(n) for j in range(n)}
    XB = sum(outs[(i, i)] for i in range(n)); D = XB.shape[0]
    Y = np.block([[outs[(i, j)] for j in range(n)] for i in range(n)])
    eb, Ub = np.linalg.eigh(0.5 * (XB + XB.T)); er, Ur = np.linalg.eigh(0.5 * (Y + Y.T))
    eb = np.maximum(eb, 1e-300); er = np.maximum(er, 1e-300)
    ic = -np.sum(eb * np.log2(eb)) + np.sum(er * np.log2(er))
    if not need_grad:
        return ic, None
    GB = (Ub * (np.log2(eb) + 1 / np.log(2))) @ Ub.T
    GR = (Ur * (np.log2(er) + 1 / np.log(2))) @ Ur.T
    AB = ch.adjoint(GB)
    gs = []
    for i in range(n):
        g = -2 * AB @ vs[i]
        for j in range(n):
            g += 2 * ch.adjoint(GR[i * D:(i + 1) * D, j * D:(j + 1) * D]) @ vs[j]
        gs.append(g)
    return ic, gs
