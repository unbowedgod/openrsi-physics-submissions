"""(1) Random sample: uniform random admissible points in each of the 99 released sweep roots,
    checked with the interval evaluator of hept_check (rigorous admissibility + rigorous value).
(2) Adversarial search: vectorised random-descent chains that minimise the swept functional
    over admissible configurations (float), then every end point re-checked with intervals.
Usage: python -I search.py <scripts_dir> <release_root> <out_json> <seed> <n_per_root> <chains> <iters>
"""
import sys, os, json, math, time
import numpy as np
sys.path.insert(0, sys.argv[1]); import hept_check as H
rel, outp = sys.argv[2], sys.argv[3]
seed, n_per_root, nchains, iters = map(int, sys.argv[4:8])
D = H.Data(os.path.join(rel, 'runs', 'f_w030.npy'), os.path.join(rel, 'runs', 'D5_nodes.npy'), os.path.join(rel, 'runs', 'D5_bins.json'))
rng = np.random.default_rng(seed)
PER = 2 * math.pi / 7
TAU = 1.5326754446782214
PDL = np.array([1.9149801085827802, 0.8896160033521987, 1.6007220522123422, 0.7941123162104686, 0.34531336569764104, 0.34531336569764104])
from mpmath import iv
def lo(v): return float(H.lo_fr(v))
def hi(v): return float(H.hi_fr(v))
def dist_dl(P):
    dd = np.abs(P[:, :3] - PDL[:3]).max(1)
    dt = np.abs((P[:, 3:] - PDL[3:] + PER / 2) % PER - PER / 2).max(1)
    return np.maximum(dd, dt)
def roots(mode):
    d = os.path.join(rel, 'runs', 'sweep_main_a1' if mode == 'main' else 'sweep_obt_a1'); out = []
    for f in sorted(os.listdir(d)):
        if not f.endswith('.log'): continue
        a = [l for l in open(os.path.join(d, f), encoding='utf-8') if l.startswith('argv ')][0]
        r = json.loads(json.loads(a[5:])[5]); out.append((f[:-4], np.array(r['lo']), np.array(r['hi'])))
    return out
def rigorous(P, mode):
    """returns (status, lower bound of lhs - TAU, lower bound of lhs - acrit) at the exact float point P."""
    if not D.separated_iv(P): return ('not certified separated', None, None)
    G = D.geom_iv(P)
    if not (G['circ_ok'] and G['longest01']): return ('not certified admissible', None, None)
    if mode == 'main':
        if not G['nonobtuse']: return ('not certified nonobtuse', None, None)
        v = D.b_iv(P)
    else:
        v = D.obt_lhs_iv(P)
        if v is None: return ('angle undecided', None, None)
    return ('ok', lo(v - H.TAU), lo(v - H.ACRIT))
res = dict(seed=seed, random_sample={}, search={})
t0 = time.time()
# ---------------- (1) random sample per root ----------------
for mode in ('main', 'obt'):
    worst = None; n_ok = 0; n_fail = 0; per_root = {}
    for name, lo_, hi_ in roots(mode):
        lo2 = np.maximum(lo_, [0, 0, 0, 0, 0, 0]); hi2 = np.minimum(hi_, [4, 2, 3.5, PER, PER, PER])
        P = lo2 + (hi2 - lo2) * rng.random((20000, 6))
        P = P[H.admissible_float(P, mode)][:n_per_root]
        mins = []
        for p in P:
            st, m_tau, m_ac = rigorous(p, mode)
            if st != 'ok': continue
            n_ok += 1; mins.append(m_tau)
            if m_tau < 0: n_fail += 1
            if worst is None or m_tau < worst[0]: worst = (m_tau, name, p.tolist())
        per_root[name] = dict(n=len(mins), min_margin_vs_tau=min(mins) if mins else None)
    res['random_sample'][mode] = dict(points_checked=n_ok, below_tau=n_fail, worst=worst, per_root=per_root)
    print(mode, 'random sample', n_ok, 'checked;', n_fail, 'below tau; worst', worst[:2], round(time.time() - t0), 's', flush=True)
json.dump(res, open(outp, 'w'), indent=1)
# ---------------- (2) adversarial descent ----------------
def objective(P, mode): return D.b_float(P) if mode == 'main' else D.obt_float(P)
for mode in ('main', 'obt'):
    blo = np.array([2 * math.cos(math.pi / 7), 0, 1.2 if mode == 'main' else 0.8, 0, 0, 0]); bhi = np.array([4, 2, 3.5, PER, PER, PER])
    if mode == 'obt': blo[0] = 2.548
    P = np.empty((0, 6))
    while len(P) < nchains:
        Q = blo + (bhi - blo) * rng.random((50000, 6)); P = np.concatenate([P, Q[H.admissible_float(Q, mode)]])
    P = P[:nchains]; val = objective(P, mode)
    sig = np.tile(0.05 * (bhi - blo), (nchains, 1)); stall = np.zeros(nchains, int)
    for it in range(iters):
        Q = P + sig * rng.standard_normal(P.shape)
        Q[:, 3:] %= PER
        ok = H.admissible_float(Q, mode)
        v = np.full(nchains, np.inf); v[ok] = objective(Q[ok], mode)
        acc = v < val
        P[acc] = Q[acc]; val[acc] = v[acc]; stall[acc] = 0; stall[~acc] += 1
        shrink = stall >= 25; sig[shrink] *= 0.5; stall[shrink] = 0
        if it % 200 == 0:
            far = dist_dl(P) > 0.05 if mode == 'main' else np.ones(nchains, bool)
            print(mode, it, 'min', val.min(), 'min away from DL', val[far].min() if far.any() else None, round(time.time() - t0), 's', flush=True)
    order = np.argsort(val)
    far = dist_dl(P) > 0.05 if mode == 'main' else np.ones(nchains, bool)
    recs = []
    picks = list(order[:20]) + [i for i in order if far[i]][:40]
    seen = set()
    for i in picks:
        if i in seen: continue
        seen.add(i)
        st, m_tau, m_ac = rigorous(P[i], mode)
        recs.append(dict(point=P[i].tolist(), float_value=float(val[i]), dist_to_DL=float(dist_dl(P[i:i + 1])[0]),
                         status=st, lb_minus_tau=m_tau, lb_minus_acrit=m_ac, min_pair_gap=float(H.gaps_float(P[i]).min())))
    res['search'][mode] = dict(chains=nchains, iters=iters, global_min_float=float(val.min()),
                               min_away_from_DL_float=float(val[far].min()) if far.any() else None,
                               n_far=int(far.sum()), records=recs)
    print(mode, 'done; global min', val.min(), 'min away', val[far].min() if far.any() else None, flush=True)
    json.dump(res, open(outp, 'w'), indent=1)
print('total', round(time.time() - t0), 's')
