"""Screen: can the exact optimal vertex x12 of the base program be extended by the extra copy step?
FEASIBLE  -> candidate value >= base value (no improvement possible, rigorous up to LP tolerance).
INFEASIBLE -> candidate cuts this vertex; needs a full LP solve.
usage: python screen.py x12.json cands.txt out.tsv"""
import sys, json, time, numpy as np, highspy, psutil
from fractions import Fraction as Fr
import copylp, fastlp

def screen(prog, X):
    t = time.time()
    P = copylp.build([prog], True)
    nr, m, ineq, eqs = fastlp.reduce(P)
    nbase = len(copylp.parse(X['program'])[0])
    basemask = (1 << nbase) - 1
    fixed = {}
    for (b, mask), col in P['cols'].items():
        if mask & ~basemask: continue
        v = float(Fr(X["x"][str(mask)])); r = m[col]
        if r in fixed and abs(fixed[r] - v) > 1e-12:
            return 'CONFLICT', time.time() - t
        fixed[r] = v
    free = np.ones(nr, bool); free[list(fixed)] = False
    rows = [d for d in ineq if any(free[k] for k, _ in d)]
    erows = [d for d in eqs if any(free[k] for k, _ in d)]
    # check fully fixed rows (should hold)
    for d in ineq:
        if not any(free[k] for k, _ in d) and sum(fixed[k] * v for k, v in d) < -1e-9: return 'BASEVIOL', 0
    lo = np.zeros(nr); hi = np.full(nr, highspy.kHighsInf)
    for r, v in fixed.items(): lo[r] = hi[r] = v
    allr = rows + erows
    A = fastlp.tomat(allr, nr).tocsc()
    rl = np.array([0.0] * len(allr)); rh = np.array([highspy.kHighsInf] * len(rows) + [0.0] * len(erows))
    h = highspy.Highs(); h.setOptionValue('output_flag', False); h.setOptionValue('threads', 1); h.setOptionValue('solver', 'ipm')
    lp = highspy.HighsLp(); lp.num_col_ = nr; lp.num_row_ = len(allr)
    lp.col_cost_ = np.zeros(nr); lp.col_lower_ = lo; lp.col_upper_ = hi
    lp.row_lower_ = rl; lp.row_upper_ = rh
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = A.indptr; lp.a_matrix_.index_ = A.indices; lp.a_matrix_.value_ = A.data.astype(float)
    h.passModel(lp); h.run()
    st = h.getModelStatus()
    s = {highspy.HighsModelStatus.kOptimal: 'FEASIBLE', highspy.HighsModelStatus.kInfeasible: 'INFEASIBLE'}.get(st, str(st))
    return s, time.time() - t

if __name__ == '__main__':
    X = json.load(open(sys.argv[1]))
    progs = [l.strip() for l in open(sys.argv[2]) if l.strip()]
    out = sys.argv[3]
    try: done = {l.split('\t')[1].strip() for l in open(out)}
    except FileNotFoundError: done = set()
    pr = psutil.Process()
    with open(out, 'a') as f:
        for p in progs:
            if p in done: continue
            try: s, dt = screen(p, X)
            except Exception as e: s, dt = 'ERR:' + repr(e)[:60], 0
            f.write('%s\t%s\t%.1fs\t%dMB\n' % (s, p, dt, pr.memory_info().peak_wset >> 20)); f.flush()
