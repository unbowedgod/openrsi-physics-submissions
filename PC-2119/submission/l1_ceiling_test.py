"""Does Eriksson's l1 ceiling (sum_{a != I} |lambda_a| <= 2^n - 1 on EB_n) together with PPT_2 already force EB_2 ⊆ L_2?
LP: max of each L_2 facet over PPT_2 ∩ {l1 <= 3} (and also ∩ C_2)."""
import json, numpy as np
from scipy.optimize import linprog
from p2_exact import P_rows
rows = P_rows(2)
ppt = np.array(rows[:32], float); cl = np.array(rows[32:], float)
for r in json.load(open('facets_L2.json')):
    g = np.array(r['g'][1:], float)
    for name, R in (('PPT∩l1', ppt), ('PPT∩C∩l1', np.vstack([ppt, cl]))):
        # vars: lambda(15), u(15);  R: b + A x >= 0 -> -A x <= b ; |x| <= u ; sum u <= 3
        A1 = np.hstack([-R[:, 1:], np.zeros((len(R), 15))]); b1 = R[:, 0]
        A2 = np.vstack([np.hstack([np.eye(15), -np.eye(15)]), np.hstack([-np.eye(15), -np.eye(15)]),
                        np.concatenate([np.zeros(15), np.ones(15)])[None]])
        b2 = np.concatenate([np.zeros(30), [3.0]])
        res = linprog(-np.concatenate([g, np.zeros(15)]), A_ub=np.vstack([A1, A2]), b_ub=np.concatenate([b1, b2]),
                      bounds=(None, None), method='highs')
        print(f"orbit {r['orbit_size']:5d} h={r['h']}  max over {name} = {-res.fun:.6f}")
