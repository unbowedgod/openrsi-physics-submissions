"""Exact rational dual certificate for the copy-program LP bound.

Solves the reduced LP (pair equalities merged, free columns) with HiGHS IPM+crossover,
takes the optimal basis, solves the square dual system exactly with python-flint,
then expands to a full-coordinate certificate:
    Ing = nu*h_N + sum_i lam_i * s_i + sum_j mu_j * e_j      (identity in all block coords)
where s_i are elemental Shannon rows of the block (lam_i >= 0) and e_j are copy / symmetry
equalities (mu_j free). Output JSON."""
import sys, json, time
import numpy as np, highspy, flint
from fractions import Fraction as Fr
import copylp, fastlp


def lp_basis(progs):
    P = copylp.build(progs, sym=True)
    nr, m, ineq, eqs = fastlp.reduce(P)
    c = np.zeros(nr)
    for k, v in enumerate(copylp.ing_vec(P['ncol'])):
        if v:
            c[m[k]] += v
    eqs = list(eqs) + [((m[14], 1),)]
    rows = list(ineq) + eqs
    lo = [0.0] * len(ineq) + [0.0] * (len(eqs) - 1) + [1.0]
    hi = [highspy.kHighsInf] * len(ineq) + [0.0] * (len(eqs) - 1) + [1.0]
    A = fastlp.tomat(rows, nr).tocsc()
    h = highspy.Highs()
    h.setOptionValue('output_flag', False)
    h.setOptionValue('solver', 'ipm'); h.setOptionValue('run_crossover', 'on')
    h.setOptionValue('threads', 1)
    lp = highspy.HighsLp()
    lp.num_col_ = nr; lp.num_row_ = len(rows)
    lp.col_cost_ = c
    lp.col_lower_ = np.full(nr, -highspy.kHighsInf); lp.col_upper_ = np.full(nr, highspy.kHighsInf)
    lp.row_lower_ = np.array(lo); lp.row_upper_ = np.array(hi)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = A.indptr; lp.a_matrix_.index_ = A.indices; lp.a_matrix_.value_ = A.data.astype(float)
    h.passModel(lp); h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal, h.getModelStatus()
    basis = h.getBasis(); sol = h.getSolution()
    rstat = [s != highspy.HighsBasisStatus.kBasic for s in basis.row_status]
    cstat = [s == highspy.HighsBasisStatus.kBasic for s in basis.col_status]
    return P, nr, m, ineq, eqs, rows, c, rstat, cstat, -h.getInfo().objective_function_value, np.array(sol.col_value)


def exact_dual(nr, rows, c, nonbasic):
    """solve sum_{i in NB} y_i * rows_i = c exactly (square system)."""
    idx = [i for i, nb in enumerate(nonbasic) if nb]
    assert len(idx) == nr, (len(idx), nr)
    M = flint.fmpq_mat(nr, nr)
    for jj, i in enumerate(idx):
        for k, v in rows[i]:
            M[k, jj] = v
    b = flint.fmpq_mat(nr, 1)
    for k in range(nr):
        b[k, 0] = int(c[k])
    y = M.solve(b)
    return {i: Fr(int(y[jj, 0].p), int(y[jj, 0].q)) for jj, i in enumerate(idx)}


def exact_primal(nr, rows, rhs, nonbasic_rows, basic_cols):
    """primal vertex: tight rows (nonbasic) as equalities."""
    idx = [i for i, nb in enumerate(nonbasic_rows) if nb]
    M = flint.fmpq_mat(len(idx), nr); b = flint.fmpq_mat(len(idx), 1)
    for r, i in enumerate(idx):
        for k, v in rows[i]:
            M[r, k] = v
        b[r, 0] = rhs[i]
    x = M.solve(b)
    return [Fr(int(x[k, 0].p), int(x[k, 0].q)) for k in range(nr)]


def run(prog, out):
    t = time.time()
    P, nr, m, ineq, eqs, rows, c, rstat, cstat, val, xf = lp_basis([prog])
    print('LP', val, 'nr', nr, 'rows', len(rows), '%.0fs' % (time.time() - t), flush=True)
    y = exact_dual(nr, rows, c, rstat)
    nin = len(ineq)
    neg = [i for i, v in y.items() if i < nin and v < 0]
    nu = y[len(rows) - 1]
    print('nu', nu, float(nu), 'negative lambdas', len(neg), flush=True)
    assert not neg
    rhs = [0] * (len(rows) - 1) + [1]
    x = exact_primal(nr, rows, rhs, rstat, cstat)
    # --- expand to full coordinates ---
    # map reduced ineq tuple -> one original row index of P['ineq']
    def key(d):
        o = {}
        for k, v in d.items():
            o[m[k]] = o.get(m[k], 0) + v
        return tuple(sorted((k, v) for k, v in o.items() if v))
    first_in = {}
    for i, d in enumerate(P['ineq']):
        first_in.setdefault(key(d), i)
    first_eq = {}
    pair_eq, other_eq = [], []
    for i, d in enumerate(P['eq']):
        if len(d) == 2 and sorted(d.values()) == [-1, 1]:
            pair_eq.append(i)
        else:
            first_eq.setdefault(key(d), i)
    n = P['ncol']
    lam = {}; mu = {}
    resid = [Fr(0)] * n
    ing = copylp.ing_vec(n)
    for k in range(n):
        resid[k] = Fr(int(ing[k]))
    resid[14] -= nu
    for i, v in y.items():
        if v == 0:
            continue
        if i < nin:
            j = first_in[rows[i]]; lam[j] = lam.get(j, 0) + v
            for k, cc in P['ineq'][j].items():
                resid[k] -= v * cc
        elif i < len(rows) - 1:
            j = first_eq[rows[i]]; mu[j] = mu.get(j, 0) + v
            for k, cc in P['eq'][j].items():
                resid[k] -= v * cc
    # resid now sums to zero on each merged class; push along pair equalities (spanning forest)
    adj = {}
    for i in pair_eq:
        a, b = P['eq'][i].keys()
        adj.setdefault(a, []).append((b, i)); adj.setdefault(b, []).append((a, i))
    seen = set()
    for root in range(n):
        if root in seen:
            continue
        # BFS tree
        order = [root]; parent = {root: None}; seen.add(root)
        for u in order:
            for w, i in adj.get(u, []):
                if w not in seen:
                    seen.add(w); parent[w] = (u, i); order.append(w)
        for u in reversed(order[1:]):
            if resid[u] != 0:
                p, i = parent[u]
                d = P['eq'][i]; cu = d[u]
                coef = resid[u] / cu
                mu[i] = mu.get(i, 0) + coef
                for k, cc in d.items():
                    resid[k] -= coef * cc
        assert resid[root] == 0, ('class residual', root, resid[root])
    assert all(r == 0 for r in resid)
    # primal point on original coords
    orig = [x[m[k]] for k in range(15)]
    cert = dict(program=prog, symmetry='G={id,(ab),(cd),(ab)(cd)} imposed on the 15 original coordinates',
                nu=str(nu), bound=str(-nu),
                lambda_={str(j): str(v) for j, v in sorted(lam.items()) if v != 0},
                mu={str(j): str(v) for j, v in sorted(mu.items()) if v != 0},
                primal_original={str(k + 1): str(orig[k]) for k in range(15)},
                primal_full=[str(x[m[k]]) for k in range(n)])
    json.dump(cert, open(out, 'w'), indent=0)
    print('wrote', out, 'lam', len(cert['lambda_']), 'mu', len(cert['mu']), 'bound', -nu, flush=True)


if __name__ == '__main__':
    run(sys.argv[1], sys.argv[2])
