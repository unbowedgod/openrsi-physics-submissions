"""Another optimal vertex of the base program: optimal face (Ing = -val*h_N) + random objective. -> json like x12.json (floats)"""
import sys, json, numpy as np, highspy
from fractions import Fraction as Fr
import copylp, fastlp
prog, val, seed, out = sys.argv[1], Fr(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
P = copylp.build([prog], True); nr, m, ineq, eqs = fastlp.reduce(P)
c = np.zeros(nr)
for k, v in enumerate(copylp.ing_vec(P['ncol'])):
    if v: c[m[k]] += v
face = tuple(sorted((k, float(v)) for k, v in enumerate(c) if v))
eqs = list(eqs) + [((m[14], 1),), face]
rows = list(ineq) + eqs
lo = [0.0] * len(ineq) + [0.0] * (len(eqs) - 2) + [1.0, -float(val)]
hi = [highspy.kHighsInf] * len(ineq) + [0.0] * (len(eqs) - 2) + [1.0, -float(val)]
A = fastlp.tomat(rows, nr).tocsc()
rng = np.random.default_rng(seed); obj = rng.normal(size=nr)
h = highspy.Highs(); h.setOptionValue('output_flag', False); h.setOptionValue('threads', 1)
h.setOptionValue('solver', 'ipm'); h.setOptionValue('run_crossover', 'on')
lp = highspy.HighsLp(); lp.num_col_ = nr; lp.num_row_ = len(rows)
lp.col_cost_ = obj; lp.col_lower_ = np.zeros(nr); lp.col_upper_ = np.full(nr, 12.0)
lp.row_lower_ = np.array(lo); lp.row_upper_ = np.array(hi)
lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
lp.a_matrix_.start_ = A.indptr; lp.a_matrix_.index_ = A.indices; lp.a_matrix_.value_ = A.data.astype(float)
h.passModel(lp); h.run(); print(h.getModelStatus())
x = np.array(h.getSolution().col_value)
json.dump(dict(program=prog, value=str(val), x={str(mask): repr(float(x[m[col]])) for (b, mask), col in P['cols'].items()}), open(out, 'w'))
