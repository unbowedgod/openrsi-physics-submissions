import sys, json, math, time, numpy as np, flint
from flint import fmpq, fmpq_poly
from fractions import Fraction as Fr
import lp2, lp_sinc, certify
from adapt import pieces_from_beta

def neg_points(P, lo, hi, depth, maxdepth, out):
    sub = P(fmpq_poly([lo, hi - lo]))
    ok, _ = certify.bern_nonneg(sub)
    if ok: return
    if depth >= maxdepth:
        out.append((lo + hi) / 2); return
    mid = (lo + hi) / 2
    if P(mid) < 0: out.append(mid)
    neg_points(P, lo, mid, depth + 1, maxdepth, out); neg_points(P, mid, hi, depth + 1, maxdepth, out)

J, l0, D = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); eps = float(sys.argv[4]); rpu = int(sys.argv[5]); a = float(sys.argv[6]); iters = int(sys.argv[7])
t0 = time.time(); d = lp2.build(J, l0, D, rpu)
for it in range(iters):
    st, val, x = lp2.solve(d, a, eps)
    if val is None: print('status', st); break
    cert = lp2.to_cert(d, x, a)
    json.dump(cert, open('cert_J%d_l%d.json' % (J, l0), 'w'))
    beta_q = [fmpq(*map(int, b.split('/'))) for b in cert['beta']]
    P = pieces_from_beta(beta_q, J)
    pts = []
    for m in range(J):
        neg_points(P[m], fmpq(2 * m), fmpq(2 * m + 2), 0, 10, pts)
    pts = sorted(set(Fr(int(p.p), int(p.q)) for p in pts))
    ded = []
    for p_ in pts:
        if not ded or p_ - ded[-1] >= Fr(1, 64): ded.append(p_)
    pts = ded
    print(json.dumps(dict(it=it, bound=val, nneg=len(pts), first=[str(z) for z in pts[:4]], secs=round(time.time() - t0, 1))), flush=True)
    if not pts: break
    rows = []
    for r in pts:
        ra = flint.arb(r.numerator) / r.denominator
        Hs = [flint.arb(0)] + [lp_sinc.H_arb(2 * l, ra) for l in range(1, J + 1)]
        rows.append([float(sum((d['Cmap'][l][v] * Hs[l] for l in range(J + 1) if d['Cmap'][l][v]), flint.arb(0)).mid()) for v in range(d['nvar'])])
    d['G'] = np.vstack([d['G'], np.array(rows)])
