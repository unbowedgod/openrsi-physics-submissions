"""Exact check (FLINT integer ranks) that the n = 3 witness in cert_n3.json defines a FACET of L_3.
Adapted from the referee's rank check (rr_face.py) to the package's own exact_core.
All tight vertices satisfy g.v = bound on a hyperplane that misses the origin, so rank[1 v] <= 63 on them;
rank 63 on the tight set (with rank 64 over all vertices, i.e. L_3 full-dimensional) means a facet."""
import json
import flint
import exact_core as E

c = json.load(open('cert_n3.json'))
gi = c['g_integer_form']['coefficients']; bound = c['g_integer_form']['bound']
LAB = E.labels(3)[1:]
V = [[1] + [chi.get(P, 0) for P in LAB] for chi in E.lagrangian_characters(3)]
vals = [sum(gi.get(P, 0) * x for P, x in zip(LAB, v[1:])) for v in V]
T = [v for v, s in zip(V, vals) if s == bound]
r_all, r_T = flint.fmpz_mat(V).rank(), flint.fmpz_mat(T).rank()
print(f'L_3: {len(V)} vertices, exact rank of [1 v] = {r_all} (64 = full-dimensional in R^63)')
print(f'witness: max g.v = {max(vals)} (bound {bound}); tight vertices: {len(T)}, exact rank of [1 v] on them = {r_T}')
assert len(V) == 1080 and max(vals) == bound and r_all == 64 and len(T) == 225 and r_T == 63
print('RESULT: the n = 3 witness defines a facet of L_3')
