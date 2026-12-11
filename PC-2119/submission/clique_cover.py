"""Anticommuting-clique-cover bound.

Lemma: if A is a set of pairwise anticommuting Paulis then sum_{Q in A} Tr(rho Q)^2 <= 1 for every state rho.
So for v supported on A and states a, b (and c with |c_Q| <= 1):
    sum_Q v_Q a_Q b_Q (c_Q) <= ||v||_inf * sum_{Q in A} |a_Q||b_Q| <= ||v||_inf.
Hence for any decomposition g = sum_A v_A (v_A supported on an anticommuting set A),
    max over states of g.(a∘b) and of g.(a∘b∘c) <= sum_A ||v_A||_inf =: cover bound.
Computed as an LP over all maximal anticommuting sets (maximal cliques of the anticommutation graph).
"""
import json, sys
import numpy as np
import networkx as nx
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
from pauli import paulis, labels


def anticommuting_cliques(n):
    PS = paulis(n)
    N = len(PS)
    G = nx.Graph()
    G.add_nodes_from(range(1, N))
    for i in range(1, N):
        for j in range(i + 1, N):
            if np.allclose(PS[i] @ PS[j], -PS[j] @ PS[i]):
                G.add_edge(i, j)
    return [sorted(c) for c in nx.find_cliques(G)]


def cover_bound(g, cliques):
    """min sum_A t_A  s.t. sum_A v_{A,Q} = g_Q, -t_A <= v_{A,Q} <= t_A."""
    pairs = [(a, q) for a, A in enumerate(cliques) for q in A]
    nv, nt = len(pairs), len(cliques)
    c = np.concatenate([np.zeros(nv), np.ones(nt)])
    N = len(g)
    Aeq = lil_matrix((N - 1, nv + nt))
    for k, (a, q) in enumerate(pairs):
        Aeq[q - 1, k] = 1
    Aub = lil_matrix((2 * nv, nv + nt))
    for k, (a, q) in enumerate(pairs):
        Aub[2 * k, k] = 1;  Aub[2 * k, nv + a] = -1
        Aub[2 * k + 1, k] = -1; Aub[2 * k + 1, nv + a] = -1
    res = linprog(c, A_ub=Aub.tocsr(), b_ub=np.zeros(2 * nv), A_eq=Aeq.tocsr(), b_eq=np.array(g[1:], float),
                  bounds=(None, None), method='highs')
    assert res.status == 0
    v = res.x[:nv]
    dec = {}
    for k, (a, q) in enumerate(pairs):
        if abs(v[k]) > 1e-9:
            dec.setdefault(a, {})[q] = v[k]
    return res.fun, dec


if __name__ == '__main__':
    n = 2
    cl = anticommuting_cliques(n)
    print(f'n={n}: {len(cl)} maximal anticommuting sets, sizes {sorted(set(map(len, cl)))}')
    for fname, key, bkey in (('facets_L2.json', 'g', 'h'), ('facets_n2.json', 'f', 'b')):
        print('==', fname)
        for r in json.load(open(fname)):
            val, dec = cover_bound(r[key], cl)
            print(f"  orbit size {r['orbit_size']:5d}  bound {r[bkey]}  cover = {val:.9f}  {'TIGHT' if val < r[bkey] + 1e-7 else ''}")
