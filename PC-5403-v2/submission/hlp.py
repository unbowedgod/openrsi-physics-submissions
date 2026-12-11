"""highspy backend for fastlp (IPM, no crossover, 1 thread)."""
import numpy as np, highspy, time, sys
import copylp, fastlp


def solve(progs, sym=True, crossover=False, fix=None, tol=1e-9):
    P = copylp.build(progs, sym)
    nr, m, ineq, eqs = fastlp.reduce(P)
    c = np.zeros(nr)
    for k, v in enumerate(copylp.ing_vec(P['ncol'])):
        if v:
            c[m[k]] += v
    eqs = list(eqs) + [((m[14], 1),)]
    lo = [0.0] * len(ineq) + [0.0] * (len(eqs) - 1) + [1.0]
    hi = [highspy.kHighsInf] * len(ineq) + [0.0] * (len(eqs) - 1) + [1.0]
    if fix:
        for mk, val in fix.items():
            eqs.append(((m[mk - 1], 1),)); lo.append(val); hi.append(val)
    rows = list(ineq) + eqs
    A = fastlp.tomat(rows, nr).tocsc()
    h = highspy.Highs()
    h.setOptionValue('output_flag', False)
    h.setOptionValue('solver', 'ipm')
    h.setOptionValue('run_crossover', 'on' if crossover else 'off')
    h.setOptionValue('threads', 1)
    lp = highspy.HighsLp()
    lp.num_col_ = nr; lp.num_row_ = len(rows)
    lp.col_cost_ = c; lp.col_lower_ = np.zeros(nr); lp.col_upper_ = np.full(nr, highspy.kHighsInf)
    lp.row_lower_ = np.array(lo); lp.row_upper_ = np.array(hi)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = A.indptr; lp.a_matrix_.index_ = A.indices; lp.a_matrix_.value_ = A.data.astype(float)
    h.passModel(lp)
    h.run()
    st = h.getModelStatus()
    info = h.getInfo()
    val = -info.objective_function_value if st == highspy.HighsModelStatus.kOptimal else None
    return val, h, m, (nr, len(rows))


if __name__ == '__main__':
    t = time.time()
    v, h, m, sz = solve(sys.argv[1:])
    print(v, sz, '%.1fs' % (time.time() - t))
