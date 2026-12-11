"""Rigorous existence + exposure enclosure for an exact bit-flipped CCZ pulse (python-flint / Arb balls).

Pulse family (exact data in pulse.json):
  N even, t_j = (2j+1-N)/(2N), j=0..N-1.  Half list q_j (j<N/2) = integers / 10^D; q_{N-1-j} = -q_j.
  For p = (S, a, b, c, d):  theta_j = q_j + a t_j + b sign(t_j) + c sin(2 pi t_j) + d sin(4 pi t_j)   (odd in t)
  N steps of duration S/N, drive u_j = exp(i theta_j) (|u|=1).
Sector k=1,2,3 (coupling sqrt(k)/2), basis (g, r), start (1,0). One exact step:
  U = [[cos(w), -i sin(w) e^{-i theta}], [-i sin(w) e^{i theta}, cos(w)]],  w = sqrt(k) S/(2N).
Antisymmetric theta => every sector propagator is a symmetric SU(2) matrix => r_k(S) purely imaginary.
Equations F(p) = (Im r_1, Im r_2, Im r_3, Im g2 conj(g1)^2, Im g3 conj(g1)^3).
At a zero: r_k = 0, |g_k| = 1, g2 conj(g1)^2 = +-1, g3 conj(g1)^3 = +-1; signs fixed by the enclosures
Re(g2 conj g1^2) < 0, Re(g3 conj g1^3) > 0 over the box => g = (z, -z^2, z^3), z = g1.
Exposure (time unit 1/Omega_max): J = int (3|r1|^2 + 3|r2|^2 + |r3|^2)/8 dt, summed exactly per step.
Krawczyk: if ||Q F(p0)|| + ||I - Q J(B)|| rho < rho (sup norms, B = cube radius rho about p0)
then p -> p - Q F(p) maps B into itself, contracts, and F has a (unique) zero in B.
usage: python cert.py pulse.json
"""
import sys, json
from fractions import Fraction
from flint import arb, acb, fmpq, ctx

ctx.prec = 256
NP = 5


def R(x, rad=None):
    """exact Fraction -> arb ball containing it (optionally widened by rad)."""
    x = Fraction(x)
    v = fmpq(x.numerator, x.denominator)
    if rad is None:
        return arb(v)
    rad = Fraction(rad)
    return arb(v, fmpq(rad.numerator, rad.denominator))


def basis(t):
    two_pi = 2 * arb.pi()
    sgn = 1 if t > 0 else -1   # t is an exact nonzero point ball
    return [t, arb(sgn), (two_pi * t).sin(), (2 * two_pi * t).sin()]


def propagate(N, q, p, want_jac=True):
    """p: list of 5 arb (balls). Returns final (g,r) per sector, their derivatives, exposure ball."""
    S = p[0]
    tau = S / N
    tj = [R(Fraction(2 * j + 1 - N, 2 * N)) for j in range(N)]
    qq = q + [-x for x in q[::-1]]
    sk = [arb(1), arb(2).sqrt(), arb(3).sqrt()]
    W = [arb(3) / 8, arb(3) / 8, arb(1) / 8]
    I = acb(0, 1)
    out = []
    expo = arb(0)
    for k in range(3):
        Om = sk[k]
        w = Om * tau / 2
        cw, sw = w.cos(), w.sin()
        dcw, dsw = -sw * Om / (2 * N), cw * Om / (2 * N)        # d/dS
        th_full = Om * tau
        Ic2 = tau / 2 + th_full.sin() / (2 * Om)
        Is2 = tau / 2 - th_full.sin() / (2 * Om)
        Ics = (1 - th_full.cos()) / (2 * Om)
        g, r = acb(1), acb(0)
        dg = [acb(0)] * NP
        dr = [acb(0)] * NP
        for j in range(N):
            bj = basis(tj[j])
            theta = R(qq[j]) + p[1] * bj[0] + p[2] * bj[1] + p[3] * bj[2] + p[4] * bj[3]
            n = acb(theta.cos(), theta.sin())
            nb = n.conjugate()
            # exposure of this step (sector k): |r(t)|^2 = c^2|r|^2 + s^2|n g|^2 + 2 c s Im(conj(r) n g)
            Sr = n * g
            A = abs(r) ** 2
            B = abs(Sr) ** 2
            C = (r.conjugate() * Sr).imag
            expo += W[k] * (A * Ic2 + B * Is2 + 2 * C * Ics)
            g2 = cw * g - I * sw * nb * r
            r2 = cw * r - I * sw * n * g
            if want_jac:
                ndg, ndr = [], []
                for m in range(NP):
                    # product rule: dU * (g,r) + U * d(g,r)
                    eg = cw * dg[m] - I * sw * nb * dr[m]
                    er = cw * dr[m] - I * sw * n * dg[m]
                    if m == 0:
                        eg += dcw * g - I * dsw * nb * r
                        er += dcw * r - I * dsw * n * g
                    else:
                        bm = bj[m - 1]
                        # d n/d theta = i n, d nb/d theta = -i nb
                        eg += -I * sw * (-I * nb) * bm * r
                        er += -I * sw * (I * n) * bm * g
                    ndg.append(eg); ndr.append(er)
                dg, dr = ndg, ndr
            g, r = g2, r2
        out.append((g, r, dg, dr))
    return out, expo


def F_and_J(N, q, p, want_jac=True):
    out, expo = propagate(N, q, p, want_jac)
    (g1, r1, dg1, dr1), (g2, r2, dg2, dr2), (g3, r3, dg3, dr3) = out
    c1 = g1.conjugate()
    Z2 = g2 * c1 ** 2
    Z3 = g3 * c1 ** 3
    F = [r1.imag, r2.imag, r3.imag, Z2.imag, Z3.imag]
    Jm = None
    if want_jac:
        Jm = []
        for m in range(NP):
            dc1 = dg1[m].conjugate()
            dZ2 = dg2[m] * c1 ** 2 + g2 * 2 * c1 * dc1
            dZ3 = dg3[m] * c1 ** 3 + g3 * 3 * c1 ** 2 * dc1
            Jm.append([dr1[m].imag, dr2[m].imag, dr3[m].imag, dZ2.imag, dZ3.imag])
        Jm = [[Jm[m][i] for m in range(NP)] for i in range(5)]     # rows = equations
    return F, Jm, Z2, Z3, expo, (r1, r2, r3)


def main(path):
    """Centred-form Krawczyk test.  Everything is evaluated by ball arithmetic at the exact centre p0;
    variation over the cube B = {|p - p0|_inf <= rho} is bounded with explicit constants:
      every step U_j = cos w - i sin w H_j (H_j^2 = I, dH/dtheta and d2H/dtheta2 unitary) has
      ||dU/dtheta|| = ||d2U/dtheta2|| = |sin w| <= w,  ||dU/dS|| = w/S,  ||d2U/dS2|| = (w/S)^2,
      ||d2U/dS dtheta|| <= w/S, and |d theta_j/d p_m| = |basis_m(t_j)| <= 1.  With S >= 1 every first and
      second partial of every step is <= w_k = sqrt(k) S/(2N).  Hence for every partial state psi_k(t)
      ||d psi|| <= L := sqrt(3) S_hi / 2 and ||d2 psi|| <= L^2 + L (product rule over N steps).
      F_1..3 = Im r_k: |d2 F| <= L^2 + L.  F_4 = Im g2 conj(g1)^2, F_5 = Im g3 conj(g1)^3 (products of
      n <= 4 factors of modulus <= 1): |d F| <= nL, |d2 F| <= (nL)^2 + nL.  So M = (4L)^2 + 4L bounds all
      second partials and |J_lm(p) - J_lm(p0)| <= 5 rho M =: Delta on B.
      Exposure E = S sum_k W_k int_0^1 |r_k(S s)|^2 ds, sum W_k = 7/8 < 1:
      |dE/dp_m| <= 2 L S_hi (m >= 1), |dE/dS| <= 1 + sqrt(3) S_hi, so |E(p) - E(p0)| <= 5 rho (2 L S_hi + 1 + sqrt(3) S_hi).
    """
    d = json.load(open(path))
    N, D = d["N"], d["D"]
    q = [Fraction(int(v), 10 ** D) for v in d["q"]]
    assert len(q) == N // 2 and N % 2 == 0
    p0 = [R(v) for v in d["p0"]]                   # exact decimal centre
    rho = R(d["rho"])
    Q = [[R(v) for v in row] for row in d["Q"]]    # exact rational preconditioner
    S_hi = p0[0] + rho
    assert bool(p0[0] - rho > 1)

    F0, J0, Z2, Z3, expo, rr = F_and_J(N, q, p0, want_jac=True)
    L = arb(3).sqrt() * S_hi / 2
    M = (4 * L) ** 2 + 4 * L
    Delta = 5 * rho * M
    QF = [sum((Q[i][m] * F0[m] for m in range(5)), arb(0)) for i in range(5)]
    A = [[(1 if i == m else 0) - sum((Q[i][l] * J0[l][m] for l in range(5)), arb(0)) for m in range(5)] for i in range(5)]
    rowQ = [sum((abs(Q[i][l]) for l in range(5)), arb(0)) for i in range(5)]
    nQF = max(abs(v).upper() for v in QF)
    nA = max((sum((abs(A[i][m]) for m in range(5)), arb(0)) + 5 * rowQ[i] * Delta).upper() for i in range(5))
    contract = bool(nQF + nA * rho < rho)
    dZ2 = 5 * rho * 3 * L
    dZ3 = 5 * rho * 4 * L
    signs = bool(Z2.real + dZ2 < 0) and bool(Z3.real - dZ3 > 0)
    dE = 5 * rho * (2 * L * S_hi + 1 + arb(3).sqrt() * S_hi)
    E_hi = (expo + dE).upper()
    E_lo = (expo - dE).lower()
    res = {
        "N": N,
        "QF0_sup_upper": nQF.str(5, radius=False),
        "I_minus_QJ_rowsum_upper_on_box": nA.str(5, radius=False),
        "rho": rho.str(5, radius=False),
        "contraction": contract,
        "ReZ2_upper_on_box": (Z2.real + dZ2).upper().str(10, radius=False),
        "ReZ3_lower_on_box": (Z3.real - dZ3).lower().str(10, radius=False),
        "signs_ok": signs,
        "exposure_at_centre": expo.str(25),
        "exposure_lower_on_box": E_lo.str(15, radius=False),
        "exposure_upper_on_box": E_hi.str(15, radius=False),
        "duration_S_upper": S_hi.upper().str(15, radius=False),
    }
    res["verdict"] = "EXACT GATE EXISTS IN BOX" if (contract and signs) else "NOT CERTIFIED"
    print(json.dumps(res, indent=1))
    ok = contract and signs
    print(json.dumps({"valid": ok, "claim": "an exact bit-flipped CCZ (g=(z,-z^2,z^3), r=0) with |u|=1 exists in the box",
                      "exposure_upper": res["exposure_upper_on_box"] if ok else None, "N": N}))
    return res


if __name__ == "__main__":
    main(sys.argv[1])
