"""Constrained local minimisation of the swept functionals (float), active-set style:
for each pair of heptagons fix one separating edge normal (owner, edge k) and require all 7
vertices of the other heptagon to lie on the outer side of that edge line (smooth constraints);
solve with SLSQP; re-select the axes at the new point; repeat. Every end point is then checked
with the interval evaluator (rigorous admissibility and value).
Usage: python -I search2.py <scripts_dir> <release_root> <out_json> <seed> <mode> <n_starts> [start_json]
"""
import sys, os, json, math, time
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, sys.argv[1]); import hept_check as H
rel, outp, seed, mode, nst = sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5], int(sys.argv[6])
D = H.Data(os.path.join(rel, 'runs', 'f_w030.npy'), os.path.join(rel, 'runs', 'D5_nodes.npy'), os.path.join(rel, 'runs', 'D5_bins.json'))
rng = np.random.default_rng(seed)
PER = 2 * math.pi / 7; U = math.cos(math.pi / 7)
PDL = np.array([1.9149801085827802, 0.8896160033521987, 1.6007220522123422, 0.7941123162104686, 0.34531336569764104, 0.34531336569764104])
def dist_dl(p):
    return max(np.abs(p[:3] - PDL[:3]).max(), np.abs((p[3:] - PDL[3:] + PER / 2) % PER - PER / 2).max())
def obj(p): return float(D.b_float(p)[0] if mode == 'main' else D.obt_float(p)[0])
def centres(p): return [np.zeros(2), np.array([p[0], 0.0]), np.array([p[1], p[2]])]
def choose_axes(p):
    C = centres(p); T = p[3:]; ax = []
    for i, j in ((0, 1), (1, 2), (0, 2)):
        best = None
        for own, oth in ((i, j), (j, i)):
            for k in range(7):
                a = T[own] + math.pi * (2 * k + 1) / 7; n = np.array([math.cos(a), math.sin(a)])
                vo = [C[oth] + [math.cos(T[oth] + 2 * math.pi * m / 7), math.sin(T[oth] + 2 * math.pi * m / 7)] for m in range(7)]
                gap = min(n @ (v - C[own]) for v in vo) - U
                if best is None or gap > best[0]: best = (gap, own, oth, k)
        ax.append(best[1:])
    return ax
def cons_fun(p, ax):
    C = centres(p); T = p[3:]; out = []
    for own, oth, k in ax:
        a = T[own] + math.pi * (2 * k + 1) / 7; n = np.array([math.cos(a), math.sin(a)])
        for m in range(7):
            v = C[oth] + [math.cos(T[oth] + 2 * math.pi * m / 7), math.sin(T[oth] + 2 * math.pi * m / 7)]
            out.append(n @ (v - C[own]) - U)
    d, x, y = p[:3]; r02 = x * x + y * y; r12 = (x - d) ** 2 + y * y
    out += [16 * y * y - r02 * r12, d * d - r02, d * d - r12, d / 2 - x, x]
    out += [-x * (d - x) + y * y] if mode == 'main' else [d - 2.548]
    return np.array(out) - 1e-11          # small slack so end points are strictly feasible
blo = np.array([2 * U, 0, 1.2 if mode == 'main' else 0.8, -1, -1, -1]); bhi = np.array([4, 2, 3.5, 2, 2, 2])
if mode == 'obt': blo[0] = 2.548
starts = []
if len(sys.argv) > 7:
    prev = json.load(open(sys.argv[7]))['search'][mode]['records']; starts += [np.array(r['point']) for r in prev]
while len(starts) < nst:
    Q = np.array([2 * U, 0, blo[2], 0, 0, 0]) + np.array([4 - 2 * U, 2, 3.5 - blo[2], PER, PER, PER]) * rng.random((20000, 6))
    if mode == 'obt': Q[:, 0] = 2.548 + (4 - 2.548) * rng.random(len(Q))
    starts += list(Q[H.admissible_float(Q, mode)][:nst - len(starts)])
recs = []; t0 = time.time()
for si, p in enumerate(starts[:nst]):
    v0 = obj(p)
    for outer in range(6):
        ax = choose_axes(p)
        r = minimize(obj, p, method='SLSQP', bounds=list(zip(blo, bhi)),
                     constraints=[dict(type='ineq', fun=cons_fun, args=(ax,))], options=dict(maxiter=300, ftol=1e-13))
        q = r.x.copy(); q[3:] %= PER
        if H.admissible_float(q, mode)[0] and obj(q) < obj(p) - 1e-14: p = q
        else: break
    recs.append(dict(start_value=v0, point=p.tolist(), value=obj(p), dist_to_DL=dist_dl(p)))
    if si % 25 == 0: print(mode, si, 'best so far', min(x['value'] for x in recs), round(time.time() - t0), 's', flush=True)
recs.sort(key=lambda x: x['value'])
# rigorous check of every end point
from mpmath import iv
def lo(v): return float(H.lo_fr(v))
for x in recs:
    p = np.array(x['point'])
    if not D.separated_iv(p): x['rigorous'] = 'not certified separated (touching at float precision)'; continue
    G = D.geom_iv(p)
    if not (G['circ_ok'] and G['longest01'] and (G['nonobtuse'] if mode == 'main' else True)):
        x['rigorous'] = 'not certified admissible'; continue
    v = D.b_iv(p) if mode == 'main' else D.obt_lhs_iv(p)
    if v is None: x['rigorous'] = 'angle undecided'; continue
    x['rigorous'] = 'ok'; x['lb_minus_tau'] = lo(v - H.TAU); x['lb_minus_acrit'] = lo(v - H.ACRIT)
far = [x for x in recs if x['dist_to_DL'] > 0.05]
summary = dict(mode=mode, seed=seed, starts=len(recs), min_value=recs[0]['value'], min_dist_to_DL=recs[0]['dist_to_DL'],
               min_value_away_from_DL=far[0]['value'] if far else None,
               n_rigorous_ok=sum(1 for x in recs if x.get('rigorous') == 'ok'),
               min_rigorous_margin_vs_tau=min((x['lb_minus_tau'] for x in recs if x.get('rigorous') == 'ok'), default=None),
               min_rigorous_margin_vs_tau_away_from_DL=min((x['lb_minus_tau'] for x in far if x.get('rigorous') == 'ok'), default=None))
json.dump(dict(summary=summary, records=recs), open(outp, 'w'), indent=1)
print(json.dumps(summary), round(time.time() - t0), 's', flush=True)
