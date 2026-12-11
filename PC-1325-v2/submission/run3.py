"""Cutting-plane loop (points + Bernstein-interval rows), a-update, checkpoints, package certifier.

Usage: python run3.py J D a0 eps rpu prec tag [a_rounds] [tol]
  - point cuts at the exact minimiser of each negative cluster;
  - for each depth-10 dyadic interval where the Bernstein test still fails (and G has no negative sample in it),
    the LP gets the constraint "all Bernstein coefficients of G on that interval >= 0" (linear in beta);
  - when the exact search is clean (or only undecided intervals remain), the UNCHANGED package certifier is run.
"""
import sys, os, json, math, time, subprocess
from fractions import Fraction as Fr
import flint
from flint import arb, arb_mat
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run, hp

_here = os.path.dirname(os.path.abspath(__file__))
CERTIFY = os.path.join(_here, 'certify.py')            # the package certifier, unchanged (same folder in the package)
if not os.path.exists(CERTIFY):
    CERTIFY = os.path.abspath(os.path.join(_here, '..', '..', '..', 'submissions', 'PC-1325', 'submission', 'certify.py'))


class LP3(run.LP):
    def __init__(self, J, D, prec, rs):
        super().__init__(J, D, prec, rs)
        self.margins = [None] * len(self.rs)     # None -> global eps
        self.intervals = []

    def add_rows(self, rs, margin=None):
        k = super().add_rows(rs)
        if hasattr(self, 'margins'):
            self.margins += [margin] * k
        return k

    def add_bern(self, lo, hi):
        if (lo, hi) in self.intervals:
            return 0
        R = run.bern_rows(self.prob.J, lo, hi)
        n = self.prob.n
        rows = []
        for row in R:
            e = max(run.frac_log2(v) for v in row)
            if e < -10**8:
                e = 0
            rows.extend([(-hp.A_(v) * arb(2)**(-e)).mid() for v in row])
        newK = arb_mat(len(R), n, rows)
        self.K = arb_mat(self.K.nrows() + newK.nrows(), n, self.K.entries() + newK.entries())
        self.rs = self.rs + [('B', lo, hi, k) for k in range(len(R))]
        self.margins += [0.0] * len(R)
        self.intervals.append((lo, hi))
        return len(R)

    def solve(self, a, eps, tol=1e-30, verbose=False, prec_ipm=None):
        prob = self.prob
        flint.ctx.prec = prec_ipm or prob.prec
        n = prob.n
        Erows = [hp.A_(v) for row in prob.E for v in row]
        A = arb_mat(self.K.nrows() + len(prob.E), n, self.K.entries() + Erows)
        b = [arb(-(eps if mg is None else mg)) for mg in self.margins] + [arb(1)] * len(prob.E)
        c = prob.objective(a)
        x, y, s, info = hp.ipm(A, b, c, tol=tol, verbose=verbose)
        return x, info


def certify(path):
    r = subprocess.run([sys.executable, '-I', CERTIFY, path], capture_output=True, text=True)
    try:
        return json.loads(r.stdout)
    except Exception:
        return dict(PASS=False, err=r.stderr[-500:])


def save_state(lp, tag, rpu):
    pts = [str(z) for z in lp.rs if isinstance(z, Fr) and (z * rpu).denominator != 1]
    ints = [[str(lo), str(hi)] for lo, hi in lp.intervals]
    json.dump(dict(points=pts, intervals=ints), open('state_%s.json' % tag, 'w'))


if __name__ == '__main__':
    J, D = int(sys.argv[1]), int(sys.argv[2]); a = Fr(sys.argv[3]); eps = float(sys.argv[4]); rpu = int(sys.argv[5])
    prec = int(sys.argv[6]); tag = sys.argv[7]
    a_rounds = int(sys.argv[8]) if len(sys.argv) > 8 else 3
    tol = float(sys.argv[9]) if len(sys.argv) > 9 else 1e-30
    prec_ipm = int(sys.argv[10]) if len(sys.argv) > 10 else None
    flint.ctx.threads = 1
    t0 = time.time()
    rs = [Fr(i, rpu) for i in range(1, 2 * J * rpu)]
    lp = LP3(J, D, prec, rs)
    st = 'state_%s.json' % tag
    if os.path.exists(st):
        S = json.load(open(st))
        lp.add_rows([Fr(z) for z in S['points']])
        for lo, hi in S['intervals']:
            lp.add_bern(Fr(lo), Fr(hi))
        print('restored', len(S['points']), 'points', len(S['intervals']), 'intervals', flush=True)
    print('built rows', len(lp.rs), round(time.time() - t0, 1), flush=True)
    k = 0
    best = None
    for ar in range(a_rounds):
        for it in range(40):
            x, info = lp.solve(a, eps, tol=tol, prec_ipm=prec_ipm)
            flint.ctx.prec = lp.prob.prec
            cert, lam = run.to_cert(lp.prob, x, a)
            Lf, c = run.exact_L(cert)
            pts, und = run.find_neg(cert)
            json.dump(cert, open('cert_%s_last.json' % tag, 'w'))
            if not info.get('converged'):
                print('IPM NOT CONVERGED', info['it'], info['gap'], info['rp'], info['rd'], flush=True)
            print(json.dumps(dict(ar=ar, it=it, a=str(a), ipm_obj=float(info['pobj']), ipm_it=info['it'], L=Lf, lam=lam,
                                  nneg=len(pts), nund=len(und), cJ=float(c[J]), rows=len(lp.rs), secs=round(time.time() - t0, 1))), flush=True)
            if not pts:
                out = 'cert_%s_%d.json' % (tag, k); k += 1
                json.dump(cert, open(out, 'w'))
                res = certify(out)
                print('CERTIFY', out, res.get('PASS'), res.get('L_ball'), res.get('real_space_fail_piece'), res.get('undecided'), flush=True)
                if res.get('PASS'):
                    if best is None or Lf > best[0]:
                        best = (Lf, out)
                    break
            added = 0
            if pts:
                added += lp.add_rows(run.cut_points(cert, pts, und))
            half = Fr(1, 1024)
            neg_set = set(pts)
            uint = []
            for u in und:
                lo, hi = u - half, u + half
                if not any(lo <= p_ <= hi for p_ in neg_set):
                    uint.append((lo, hi))
            if not pts or len(uint) <= 12:
                for lo, hi in uint[:40]:
                    added += lp.add_bern(lo, hi)
            save_state(lp, tag, rpu)
            print('  added rows', added, 'intervals', len(lp.intervals), flush=True)
            if added == 0:
                print('STUCK', flush=True)
                break
        if not info.get('converged'):
            print('stopping a-update: last IPM not converged', flush=True)
            break
        A = -sum(c[l] * hp.M_exact(2 * l) for l in range(1, J + 1))
        C = sum(c[l] * math.comb(l, 2) for l in range(J + 1))
        astar = (9 * float(A) / (32 * math.pi * float(C)))**(1 / 3)
        anew = Fr(round(astar * 10**5), 10**5)
        print('a* =', astar, '->', anew, 'best', best, flush=True)
        if anew == a:
            break
        a = anew
    print('DONE best', best, round(time.time() - t0, 1), flush=True)
