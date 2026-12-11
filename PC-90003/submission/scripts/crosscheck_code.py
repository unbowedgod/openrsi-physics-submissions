"""Do the code and the written proof agree? Compare bnb2.b_A / bnb2.obtuse_extra (released code, imported
by path) with the independent definitions in hept_check at random admissible points, and test the
symmetries of f claimed in Lemma 0.1/0.2 and the invariances of Lemma 1.1.
Usage: python -I crosscheck_code.py <scripts_dir> <release_root> <n> <seed>"""
import sys, os, math, numpy as np
sd, rel, n, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
sys.path.insert(0, sd); import hept_check as H
sys.path.insert(0, os.path.join(rel, 'src')); import bnb2
from mpmath import iv
D = H.Data(os.path.join(rel, 'runs', 'f_w030.npy'), os.path.join(rel, 'runs', 'D5_nodes.npy'), os.path.join(rel, 'runs', 'D5_bins.json'))
F = bnb2.FTrans(os.path.join(rel, 'runs', 'f_w030.npy'), 3, 2, mu=[-1.1684855e-12, -1.1684853e-12])
bnb2.OBT = bnb2.ObtTable4(os.path.join(rel, 'runs', 'D5_nodes.npy'), os.path.join(rel, 'runs', 'D5_bins.json'))
rng = np.random.default_rng(seed); PER = 2 * math.pi / 7
def lo(v): return float(H.lo_fr(v))
def hi(v): return float(H.hi_fr(v))
out = {}
for mode, ylo, dlo in (('main', 1.2, 2 * math.cos(math.pi / 7)), ('obt', 0.8, 2.548)):
    Q = np.array([dlo, 0, ylo, 0, 0, 0]) + np.array([4 - dlo, 2, 3.5 - ylo, PER, PER, PER]) * rng.random((200000, 6))
    P = Q[H.admissible_float(Q, mode)]
    if mode == 'obt':      # half of the sample where a transfer is active (obtuse, or a second long edge)
        d_, x_, y_ = P[:, 0], P[:, 1], P[:, 2]
        act = (-x_ * (d_ - x_) + y_ * y_ < 0) | (np.hypot(x_ - d_, y_) > 2.5483247845270696)
        P = np.concatenate([P[act][:n // 2], P[~act][:n - n // 2]])
    else:
        P = P[:n]
    B = np.stack([P, P], -1)
    code_b = bnb2.b_A(F, bnb2.box_R(B), 1).v
    disjoint = 0; maxdiff = 0.0; extra_ok = 0; extra_slack = []
    if mode == 'obt': ex = bnb2.obtuse_extra(B)
    for i, p in enumerate(P):
        mine = D.b_iv(p)
        # intervals must intersect if both evaluate the same function
        if code_b.hi[i] < lo(mine) or code_b.lo[i] > hi(mine): disjoint += 1
        maxdiff = max(maxdiff, abs(0.5 * (code_b.lo[i] + code_b.hi[i]) - lo(mine)))
        if mode == 'obt':
            lhs = D.obt_lhs_iv(p)
            if lhs is None: continue
            dout, chat = D.last_parts                 # exact: Dout lower bound, Chat upper bound
            from fractions import Fraction as Fr
            extra_slack.append((float(Fr(float(ex[i])) - (chat - dout)), chat != 0 or dout != 0))
    out[mode] = dict(points=len(P), b_intervals_disjoint=disjoint, max_mid_diff=maxdiff)
    if mode == 'obt':
        nz = [e for e, f in extra_slack if f]
        out[mode].update(n_points_with_nonzero_transfer=len(nz), min_code_extra_minus_exact_bound_nonzero=min(nz) if nz else None, max_code_extra_minus_exact_bound_nonzero=max(nz) if nz else None, min_over_all=min(e for e, f in extra_slack))
    print(mode, out[mode], flush=True)
# symmetries of f (Lemma 0.1/0.2) with the independent evaluator, at random edge configurations
p7 = iv.pi / 7; worst = {'R': 0, 'm': 0, 'S': 0}
for _ in range(60):
    r = 2 * math.cos(math.pi / 7) + (4 - 2 * math.cos(math.pi / 7)) * rng.random(); a, b = rng.random(2) * PER
    def f_at(aa, bb):   # f with phi = 0 (edge along +x): displacement (r, 0)
        return D.f_iv(iv.mpf(r), iv.mpf(0), aa, bb)
    A_, B_ = iv.mpf(a), iv.mpf(b)
    f0 = f_at(A_, B_)
    worst['R'] = max(worst['R'], hi(abs(f_at(B_ + p7, A_ + p7) + f0)))
    worst['m'] = max(worst['m'], hi(abs(f_at(p7 - B_, p7 - A_) - f0)))
    worst['S'] = max(worst['S'], hi(abs(f_at(-A_, -B_) + f0)))
print('symmetry residuals (upper bounds): f o R + f, f o m - f, f o S + f:', worst)
# invariance of b under the canonical relabellings (Lemma 1.1): cyclic relabel + mirror, by recomputing b
# from the three centres/orientations in a general position, using the independent evaluator.
def b_general(C, T):
    tot = iv.mpf(0); area2 = (C[1][0] - C[0][0]) * (C[2][1] - C[0][1]) - (C[2][0] - C[0][0]) * (C[1][1] - C[0][1])
    for i, j in ((0, 1), (1, 2), (2, 0)):
        tot += D.f_iv(C[j][0] - C[i][0], C[j][1] - C[i][1], T[i], T[j])
    return area2 / 2 + tot
wmax = 0
for p in P[:20]:
    d, x, y, t0, t1, t2 = [iv.mpf(float(v)) for v in p]
    C = [(iv.mpf(0), iv.mpf(0)), (d, iv.mpf(0)), (x, y)]; T = [t0, t1, t2]
    b0 = D.b_iv(p)
    th = iv.mpf(0.7); c, s = iv.cos(th), iv.sin(th)
    Cr = [(c * X - s * Y + 3, s * X + c * Y - 1) for X, Y in C]; Tr = [t + th for t in T]          # rigid motion
    b1 = b_general([Cr[1], Cr[2], Cr[0]], [Tr[1], Tr[2], Tr[0]])                                  # + cyclic relabel
    Cm = [(-X, Y) for X, Y in C]; Tm = [iv.pi - t for t in T]                                      # mirror x -> -x
    b2 = b_general([Cm[0], Cm[2], Cm[1]], [Tm[0], Tm[2], Tm[1]])                                  # ccw relabel
    wmax = max(wmax, hi(abs(b1 - b0)), hi(abs(b2 - b0)))
print('invariance residual of b under rigid motion + cyclic relabel and under mirror + relabel (upper bound):', wmax)
