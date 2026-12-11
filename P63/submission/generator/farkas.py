"""Dual of the equal-weight midpoint LP: maximize sum |c_m| u_m  s.t. 2 u_m <= v_a + v_b (all candidate pairs),
sum_p c_p v_p = 1, u,v >= 0. Optimum > 1 certifies the midpoint LP infeasible. A real point x>0 with
u_m = x^m, v_p = x^p satisfies the constraints (AM-GM); objective > 1 there would mean Delta(x) < 0.
We fit log x by least squares to log v (on large v) and evaluate Delta exactly at rational points."""
import sys, numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
from poly import load, trits
tb, pb = sys.argv[1:3]
k, codes, c = load(tb)
tr = np.fromfile(pb, dtype=np.int64).reshape(-1, 3)
neg = np.flatnonzero(c < 0); pos = np.flatnonzero(c > 0)
col = np.full(len(c), -1); col[neg] = np.arange(len(neg)); col[pos] = len(neg) + np.arange(len(pos))
J = len(tr); nv = len(neg) + len(pos)
rows = np.concatenate([np.arange(J)] * 3)
cols = np.concatenate([col[tr[:, 0]], col[tr[:, 1]], col[tr[:, 2]]])
vals = np.concatenate([np.full(J, 2.0), -np.ones(J), -np.ones(J)])
A = sp.csr_matrix((vals, (rows, cols)), shape=(J, nv))
Aeq = sp.csr_matrix((c[pos].astype(float), (np.zeros(len(pos), int), len(neg) + np.arange(len(pos)))), shape=(1, nv))
obj = np.zeros(nv); obj[:len(neg)] = c[neg].astype(float)  # minimize sum c_m u_m = -sum |c_m| u_m
res = linprog(obj, A_ub=A, b_ub=np.zeros(J), A_eq=Aeq, b_eq=[1.0], bounds=(0, 1e6), method='highs')
print('dual status', res.status, 'value (|neg| mass / pos mass)', -res.fun)
z = res.x
E = np.array([trits(int(x), k) for x in codes], dtype=float)
w = np.zeros(len(c)); w[neg] = z[:len(neg)]; w[pos] = z[len(neg):]
np.save(tb.replace('.bin', '.farkas.npy'), w)
sel = np.flatnonzero(w > w.max() * 1e-6)
print('support', len(sel), 'of', len(c))
X = np.hstack([E[sel], np.ones((len(sel), 1))])
sol, *_ = np.linalg.lstsq(X, np.log(w[sel]), rcond=None)
print('fitted log x', np.round(sol[:-1], 3), 'resid', np.sqrt(np.mean((X @ sol - np.log(w[sel]))**2)))
x = np.exp(sol[:-1])
val = (c * np.exp(E @ np.log(x))).astype(float)
print('Delta at fitted x (float):', val.sum(), ' neg part', val[c < 0].sum(), ' pos part', val[c > 0].sum())
