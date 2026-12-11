"""Rigorous existence proof (Krawczyk operator, Arb ball arithmetic) of an EXACT first-order amplitude-robust
global Rydberg CZ pulse of duration T (exact rational), M equal segments, |Omega(t)|=1, phases
  phi_k(c) = phi0_k + sum_{i=1..11} c_i B_ik ,  B_ik = P_i(x_k) Legendre, x_k = 2(k+1/2)/M - 1.
Model: two-level atom H = (alpha/2)[[0,e^{i phi}],[e^{-i phi},0]], h=<0|U|0>, p=<1|U|0>, '=d/dalpha.
Equations F(c)=0 (11 real): at alpha in {1, sqrt2}: Re p, Im p, Im(conj(h)h'), Re p', Im p'; and Im(h(sqrt2) conj(h(1))^2).
If K(X) = -C F(0) + (I - C J(X)) X lies in the interior of X, F has a unique zero in X (Krawczyk).
usage: krawczyk.py pulse.json T_num T_den radius [prec_bits] [record_out.json]"""
import sys, json, math
import numpy as np
from flint import arb, acb, arb_mat, ctx, fmpq

NB = 11
def main():
    d = json.load(open(sys.argv[1])); Tq = fmpq(int(sys.argv[2]), int(sys.argv[3])); rad = float(sys.argv[4])
    ctx.prec = int(sys.argv[5]) if len(sys.argv) > 5 else 128
    phi0 = np.array(d['phi'], dtype=np.float64); M = len(phi0)
    x = 2*(np.arange(M)+0.5)/M - 1
    Bf = np.polynomial.legendre.legvander(x, NB).T[1:]  # P1..P11 (P0 = gauge); float64 values used as exact dyadic constants
    T = arb(Tq); dt = T/M
    S2 = arb(2).sqrt()
    r = arb(0, rad)  # ball [-rad, rad]
    def run(box):
        """box: list of 11 arb (the c_i). Returns F (11 arb) and J (11x11 arb) enclosures valid over box."""
        e = []
        for k in range(M):
            ph = arb(float(phi0[k]))
            for i in range(NB):
                ph += arb(float(Bf[i, k]))*box[i]
            e.append(acb(ph.cos(), ph.sin()))
        res = {}
        for name, al in (('1', arb(1)), ('2', S2)):
            th = al*dt/2; c, s = th.cos(), th.sin(); dc, ds = -dt/2*s, dt/2*c
            mi = acb(0, 1)
            h, p, ha, pa = acb(1), acb(0), acb(0), acb(0)
            hi = [acb(0)]*NB; pi_ = [acb(0)]*NB; hai = [acb(0)]*NB; pai = [acb(0)]*NB
            for k in range(M):
                ek = e[k]; ekc = ek.conjugate()
                # U = c I - i s P ; U_a = dc I - i ds P ; U_phi = [[0, s e],[-s ec, 0]] ; U_aphi = [[0, ds e],[-ds ec,0]]
                def U(a, b): return (c*a - mi*s*ek*b, -mi*s*ekc*a + c*b)
                def Ua(a, b): return (dc*a - mi*ds*ek*b, -mi*ds*ekc*a + dc*b)
                def Up(a, b): return (s*ek*b, -s*ekc*a)
                def Uap(a, b): return (ds*ek*b, -ds*ekc*a)
                nh, np_ = U(h, p)
                t1, t2 = U(ha, pa); t3, t4 = Ua(h, p); nha, npa = t1+t3, t2+t4
                uph, upp = Up(h, p); upah, upap = Up(ha, pa); uaph, uapp = Uap(h, p)
                nhi, npi, nhai, npai = [], [], [], []
                for i in range(NB):
                    b = arb(float(Bf[i, k]))
                    a1, a2 = U(hi[i], pi_[i]); nhi.append(a1 + b*uph); npi.append(a2 + b*upp)
                    a1, a2 = U(hai[i], pai[i]); a3, a4 = Ua(hi[i], pi_[i])
                    nhai.append(a1 + a3 + b*(upah + uaph)); npai.append(a2 + a4 + b*(upap + uapp))
                h, p, ha, pa, hi, pi_, hai, pai = nh, np_, nha, npa, nhi, npi, nhai, npai
            res[name] = (h, p, ha, pa, hi, pi_, hai, pai)
        Fv = []; J = []
        for name in ('1', '2'):
            h, p, ha, pa, hi, pi_, hai, pai = res[name]
            q = h.conjugate()*ha
            Fv += [p.real, p.imag, q.imag, pa.real, pa.imag]
            J += [[pi_[i].real for i in range(NB)], [pi_[i].imag for i in range(NB)],
                  [(hi[i].conjugate()*ha + h.conjugate()*hai[i]).imag for i in range(NB)],
                  [pai[i].real for i in range(NB)], [pai[i].imag for i in range(NB)]]
        h1, h2 = res['1'][0], res['2'][0]; h1i, h2i = res['1'][4], res['2'][4]
        g = h2*h1.conjugate()**2
        Fv.append(g.imag)
        J.append([(h2i[i]*h1.conjugate()**2 + 2*h2*h1.conjugate()*h1i[i].conjugate()).imag for i in range(NB)])
        return Fv, J, g.real, h1
    cen = [arb(0)]*NB
    for it in range(3):  # Newton refinement of the centre in ball arithmetic (midpoints only)
        F0, J0, g0, h1 = run(cen)
        Jm = np.array([[float(v.mid()) for v in row] for row in J0])
        C = np.linalg.inv(Jm)
        Ca = arb_mat([[arb(float(v)) for v in row] for row in C])
        dc = Ca*arb_mat([[v.mid()] for v in F0])
        cen = [(cen[i] - dc[i, 0]).mid() for i in range(NB)]
        print('newton', it, max(float(abs(v).upper()) for v in F0), flush=True)
    F0, J0, g0, h1 = run(cen)
    box = [cen[i] + r for i in range(NB)]
    FX, JX, gX, h1X = run(box)
    CF = Ca*arb_mat([[v] for v in F0])
    IJ = arb_mat([[arb(1 if i == j else 0) for j in range(NB)] for i in range(NB)]) - Ca*arb_mat(JX)
    K = [-CF[i, 0] for i in range(NB)]   # K - cen
    for i in range(NB):
        for j in range(NB):
            K[i] = K[i] + IJ[i, j]*r
    kmax = max(float(abs(k).upper()) for k in K)
    ok = all(bool(abs(k) < rad) for k in K) and bool(gX < 0)
    rec = {'pulse': sys.argv[1], 'T_num': int(sys.argv[2]), 'T_den': int(sys.argv[3]), 'radius': rad, 'prec': ctx.prec,
           'basis': 'Legendre P1..P11 at x_k=2(k+1/2)/M-1', 'centre': [v.mid().str(40, radius=False) for v in cen], 'proved': ok}
    if len(sys.argv) > 6: json.dump(rec, open(sys.argv[6], 'w'), indent=1)
    print(json.dumps({'M': M, 'T': f"{Tq}", 'T_float': float(Tq.p)/float(Tq.q), 'radius': rad, 'prec': ctx.prec,
                      'max|F(center)|': max(float(abs(v).upper()) for v in F0), 'max|c_center|': max(float(abs(v).upper()) for v in cen),
                      'max|K_i|': kmax, 'K_subset_int_X': ok, 'Re_h2conj(h1)^2_upper': float(gX.upper()),
                      'theta1_over_pi': float(h1.arg().mid())/math.pi,
                      'cond(Jmid)': float(np.linalg.cond(Jm)),
                      'verdict': 'EXISTS exact robust CZ pulse with duration T' if ok else 'NOT PROVED'}))
main()
