"""Exact free moments <prod_{i<j} (s_i.s_j)^{c_ij}> over independent uniform S^{n-1} spins.
Vertex elimination: E_v[prod_k (s_v.x_k)] = sum over perfect matchings of the stubs of prod (x_a.x_b) / (n(n+2)...(n+2r-2)),
with x_a.x_a = 1 for unit spins."""
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from math import prod

def norm_edge(i, j):
    return (i, j) if i < j else (j, i)

@lru_cache(None)
def matchings(nb):
    """nb: sorted tuple of neighbour labels (with repetition). Returns dict: tuple(sorted new edges) -> multiplicity."""
    if not nb:
        return {(): 1}
    a, rest = nb[0], nb[1:]
    out = Counter()
    seen = Counter()
    for i, b in enumerate(rest):
        seen[b] += 1
    # group identical partners: choose partner label b, multiplicity = count of b in rest
    for b, cnt in seen.items():
        idx = rest.index(b)
        rem = rest[:idx] + rest[idx+1:]
        for more, mult in matchings(rem).items():
            new = more if a == b else tuple(sorted(more + (norm_edge(a, b),)))
            out[new] += mult * cnt
    return dict(out)

@lru_cache(None)
def moment(n, edges):
    """edges: sorted tuple of (i,j) with repetition."""
    if not edges:
        return Q(1)
    deg = Counter()
    for i, j in edges:
        deg[i] += 1; deg[j] += 1
    if any(d % 2 for d in deg.values()):
        return Q(0)
    v = min(deg, key=lambda x: (deg[x], x))
    nb = tuple(sorted(j if i == v else i for i, j in edges if v in (i, j)))
    others = tuple(e for e in edges if v not in e)
    r = len(nb) // 2
    den = prod(n + 2*k for k in range(r))
    tot = Q(0)
    for extra, mult in matchings(nb).items():
        tot += mult * moment(n, tuple(sorted(others + extra)))
    return tot / den

def mono(counts, pairs):
    """counts aligned with pairs -> edge tuple"""
    return tuple(sorted(e for e, c in zip(pairs, counts) for _ in range(c)))

if __name__ == "__main__":
    # sanity: <(s1.s2)^2> = 1/n ; <(s1.s2)(s2.s3)(s3.s1)> = 1/n^2 ; <(s1.s2)^4> = 3/(n(n+2))
    for n in (3, 4, 5):
        print(n, moment(n, ((0,1),(0,1))), moment(n, ((0,1),(0,2),(1,2))), moment(n, ((0,1),)*4))
