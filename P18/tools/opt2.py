import sys, json, numpy as np, cone
from cone import analyse
from kern2 import Kernel2
from scipy.optimize import minimize
q = float(sys.argv[1]); names = sys.argv[2].split(','); x0 = [float(v) for v in sys.argv[3].split(',')]
fixed = json.loads(sys.argv[4]) if len(sys.argv) > 4 else {}
maxfev = int(sys.argv[5]) if len(sys.argv) > 5 else 200
def f(x):
    kw = dict(fixed); kw.update(dict(zip(names, x)))
    k = Kernel2(**kw)
    if not k.valid(): return 1.0
    W, _, _ = analyse(1 - q, k, True)
    return -W[0]
x0 = np.array(x0)
sim = [x0] + [x0 + np.eye(len(x0))[i] * (0.02 if x0[i] < 0.3 else -0.05) for i in range(len(x0))]
res = minimize(f, x0, method='Nelder-Mead', options={'maxfev': maxfev, 'xatol': 1e-7, 'fatol': 1e-11, 'initial_simplex': np.array(sim)})
print(json.dumps({'q': q, 'margin': -res.fun, 'x': dict(zip(names, list(res.x))), 'fixed': fixed}), flush=True)
