"""Cutting-plane loop: LP solve -> round -> exact piecewise G -> evaluate on fine grid in arb -> add negative points."""
import sys, json, math, time, numpy as np, flint
from flint import fmpq, fmpq_poly
import lp_sinc, make_cert

def pieces_from_beta(beta_q, J):
    T = lp_sinc.bern_to_mono(J)
    c = [sum(beta_q[j]*T[l][j] for j in range(J+1)) for l in range(J+1)]
    Q = {}
    for kap in range(2, 2*J+1, 2):
        poly = fmpq_poly([0])
        for l in range(kap//2, J+1):
            if c[l] == 0: continue
            n = 2*l; p = l - kap//2; N = n+2
            coef = c[l]*fmpq(6, 2**(n-1)*math.factorial(n+2))*((-1)**p*math.comb(n, p))
            poly += coef*fmpq_poly([math.comb(N, i)*kap**(N-i)*(-1)**i for i in range(N+1)])
        Q[kap] = poly
    P = {}; suf = fmpq_poly([0])
    for m in range(J-1, -1, -1):
        suf = suf + Q[2*m+2]; P[m] = suf
    return P

def krow(r, J, T):
    ra = flint.arb(r.numerator)/r.denominator
    Hs = [flint.arb(0)] + [lp_sinc.H_arb(2*l, ra) for l in range(1, J+1)]
    return [float(sum((T[l][j]*Hs[l] for l in range(j, J+1) if T[l][j]), flint.arb(0)).mid()) for j in range(J+1)], float(Hs[J].mid())

if __name__ == '__main__':
    J = int(sys.argv[1]); D = int(sys.argv[2]); a = float(sys.argv[3]); eps = float(sys.argv[4]); rpu = int(sys.argv[5]); fine = int(sys.argv[6])
    iters = int(sys.argv[7]) if len(sys.argv) > 7 else 6
    L0 = int(sys.argv[8]) if len(sys.argv) > 8 else None
    t0 = time.time()
    d = lp_sinc.build(J, D, rpts_per_unit=rpu); d["l0"] = L0
    flint.ctx.prec = 12*J+200
    T = d['T']
    from fractions import Fraction as Fr
    for it in range(iters):
        G = d['G']; nrm = np.abs(G).max(axis=1)
        rr = np.array([float(z) for z in d['rs']])
        d['mvec'] = np.where(rr < 2*(L0-1) if L0 else np.ones(len(rr), bool), eps, 0.0) if L0 else np.minimum(eps, eps*1e3*d['href']/nrm)
        st, val, x = lp_sinc.solve(d, a, cJmin=1e-12)
        if val is None:
            print('LP status', st); break
        cert = make_cert.make(x, a, J, D)
        beta_q = [fmpq(*map(int, b.split('/'))) for b in cert['beta']]
        P = pieces_from_beta(beta_q, J)
        neg = []
        for m in range(J):
            ap = flint.arb_poly([flint.arb(cf.p)/cf.q for cf in P[m].coeffs()]) if P[m].degree() >= 0 else None
            if ap is None: continue
            for i in range(fine):
                r = Fr(2*m*fine + 2*i + 1, fine)  # odd points (midpoints) in units of 1/fine
                v = ap(flint.arb(r.numerator)/r.denominator)
                if v < 0 or v.contains(0) and v.mid() < 0:
                    neg.append(r)
        print(json.dumps(dict(it=it, bound=val, nneg=len(neg), first=[str(z) for z in neg[:5]], secs=round(time.time()-t0, 1))), flush=True)
        json.dump(cert, open('cert_J%d_adapt.json' % J, 'w'))
        if not neg: break
        # add rows at negative points and their neighbours
        add = sorted(set(neg))
        rows = []; hr = []
        for r in add:
            k, h = krow(r, J, T); rows.append(k); hr.append(h)
        d['G'] = np.vstack([d['G'], np.array(rows)]); d['href'] = np.concatenate([d['href'], hr]); d['rs'] = list(d['rs']) + add
