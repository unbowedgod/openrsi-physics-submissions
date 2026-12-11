"""Polymatroid utilities: subsets as bitmasks, elemental inequalities, CI models,
Ingleton instances. Ray vectors from the BBS / Studeny catalogue are 31-vectors
in cardinality-lexicographic order of nonempty subsets of {1,..,5}."""
from fractions import Fraction
from itertools import combinations, permutations
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))


def card_lex_subsets(n):
    out = []
    for k in range(1, n + 1):
        for c in combinations(range(n), k):
            out.append(sum(1 << i for i in c))
    return out


def vec_to_h(vec, n=5):
    """31-vector (card-lex) -> dict mask->value with h[0]=0."""
    order = card_lex_subsets(n)
    assert len(vec) == len(order)
    h = {0: 0}
    for m, v in zip(order, vec):
        h[m] = v
    return h


def elemental(n):
    """List of elemental inequalities as (kind, data, coeff dict). >= 0."""
    full = (1 << n) - 1
    rows = []
    for i in range(n):
        rows.append((('FD', i), {full: 1, full ^ (1 << i): -1}))
    for i, j in combinations(range(n), 2):
        rest = [k for k in range(n) if k not in (i, j)]
        for r in range(len(rest) + 1):
            for K in combinations(rest, r):
                Km = sum(1 << k for k in K)
                d = {}
                for m, c in ((Km | 1 << i, 1), (Km | 1 << j, 1), (Km | 1 << i | 1 << j, -1), (Km, -1)):
                    if m == 0:
                        continue
                    d[m] = d.get(m, 0) + c
                rows.append((('CI', i, j, Km), d))
    return rows


def evalrow(d, h):
    return sum(c * h[m] for m, c in d.items())


def is_polymatroid(h, n):
    return all(evalrow(d, h) >= 0 for _, d in elemental(n))


def tight_rows(h, n):
    return [(k, d) for k, d in elemental(n) if evalrow(d, h) == 0]


def rank_of_rows(rows, n):
    """Exact rank over Q of the row set (as vectors in R^{2^n-1})."""
    cols = list(range(1, 1 << n))
    M = [[Fraction(d.get(c, 0)) for c in cols] for d in rows]
    r = 0
    ncol = len(cols)
    for c in range(ncol):
        piv = None
        for i in range(r, len(M)):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return r


def name(mask, letters='12345'):
    return ''.join(letters[i] for i in range(len(letters)) if mask >> i & 1) or '0'


def ci_model(h, n):
    """Set of (i,j,K) with I(i;j|K)=0, plus FD list."""
    ci = set()
    fd = []
    for k, d in elemental(n):
        if evalrow(d, h) == 0:
            if k[0] == 'CI':
                ci.add(k[1:])
            else:
                fd.append(k[1])
    return ci, fd


def I(h, A, B, C=0):
    """Conditional mutual information I(A;B|C) for masks."""
    return h[A | C] + h[B | C] - h[A | B | C] - h[C]


def ingleton_values(h, n):
    """All Ingleton instances on 4 'variables' that are single elements, with
    optional conditioning on the 5th: Ing_{ij}(k,l | Z) =
    I(i;j|k)+I(i;j|l)+I(k;l)-I(i;j) (conditioned on Z for each term)."""
    out = []
    for Z in [0] + [1 << z for z in range(n)]:
        els = [e for e in range(n) if not (Z >> e & 1)]
        for quad in combinations(els, 4):
            for (i, j) in combinations(quad, 2):
                k, l = [x for x in quad if x not in (i, j)]
                i_, j_, k_, l_ = 1 << i, 1 << j, 1 << k, 1 << l
                v = (I(h, i_, j_, k_ | Z) + I(h, i_, j_, l_ | Z) + I(h, k_, l_, Z) - I(h, i_, j_, Z))
                out.append(((i, j, k, l, Z), v))
    return out


def load_rays():
    p = os.path.join(HERE, '..', 'dl', 'rays_all.json')
    return {int(k): v for k, v in json.load(open(p)).items()}


def permute_h(h, perm, n):
    """perm: list, element i -> perm[i]."""
    g = {}
    for m, v in h.items():
        mm = 0
        for i in range(n):
            if m >> i & 1:
                mm |= 1 << perm[i]
        g[mm] = v
    return g
