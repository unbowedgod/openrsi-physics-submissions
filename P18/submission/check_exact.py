"""Exact checker for an invariant-cone certificate of  p_c^site(Z^2) >= q.

Standard library only; all arithmetic in fractions.Fraction.  Usage:  python -I check_exact.py certificate.json

Model (see README/PROOF): every x in Z^2 carries a column (u, l) of two sites, each open with prob. p = 1-q.
State s = 2u + l.  Forward edge x -> x+e_i (i=1,2) is a natural connection iff E(s_x, s_{x+e_i}) = 1,
E(s, t) = u_s u_t | l_s l_t | u_s l_t.  Exploration of Z^2 from the root column pinned to 11, breadth first,
children ordered (bend, straight, minority) [root: +e1, +e2, -e1, -e2]; every expansion publishes a vector
drawn from a kernel K(y | s_parent, t_children) with y <= natural connections.

The certificate gives
  * q and the kernel parameters (rationals);
  * for each kind k in {maj, min}: a cavity interval [vlo, vhi]: every cavity posterior of a nonroot,
    non-root-child vertex of kind k, in its own oriented coordinates, is proportional to (q, q v, p) on
    (01, 10, 11) with v in [vlo, vhi]  (root children: v = 1);
  * for each kind k in {maj, min}: a convex polygon (cone generators, 3-vectors on (01,10,11), oriented
    coordinates) containing every down-message (subtree likelihood) of a vertex of that kind.
The checker verifies (1) the cones are invariant, (2) the cavity intervals are invariant, (3) stochastic
domination of the published batch over Bernoulli(q) for every expansion type, using the refined sibling
information available under the expansion order, (4) the root step.
"""
import json
import sys
from fractions import Fraction as Fr
from itertools import product

SW = (0, 2, 1, 3)                      # layer swap
DIRS = ((1, 0), (0, 1), (-1, 0), (0, -1))


def E(s, t):
    us, ls, ut, lt = s >> 1, s & 1, t >> 1, t & 1
    return (us & ut) | (ls & lt) | (us & lt)


def nat(sx, d, t):
    """natural connection between x (state sx) and its neighbour x+DIRS[d] (state t)."""
    return E(sx, t) if d < 2 else E(t, sx)


def sgn(d):
    return 1 if d < 2 else -1


def roles(a):
    """slots of a vertex reached by arrival direction a, in expansion order, with roles."""
    out = []
    for d in range(4):
        if d == (a + 2) % 4:
            continue
        if sgn(d) != sgn(a):
            r = 'min'
        elif d == a:
            r = 'str'
        else:
            r = 'bnd'
        out.append((d, r))
    order = {'bnd': 0, 'str': 1, 'min': 2}
    return sorted(out, key=lambda x: order[x[1]])


def patterns(a, kind):
    """fresh-slot subsets allowed for a vertex of this kind (minority children never have a fresh bend slot)."""
    sl = roles(a)
    res = []
    for mask in range(1 << len(sl)):
        F = [sl[i] for i in range(len(sl)) if mask >> i & 1]
        if kind == 'min' and any(r == 'bnd' for _, r in F):
            continue
        res.append(F)
    return res


class Kern:
    def __init__(self, P):
        self.P = {k: Fr(v) for k, v in P.items()}
        for k in ('d10', 'd11', 'dl10', 'dl11', 'e10', 'e11', 'dw'):
            self.P.setdefault(k, Fr(0))      # absent thinning parameters mean no thinning
        for k in ('w', 'h', 'wb', 'hb', 'w0', 'h0'):
            self.P.setdefault(k, Fr(1))      # absent retention parameters mean full retention

    def law(self, a, s, F, t):
        """list of (y, prob); F = [(dir, role)], t = child states (absolute)."""
        P = self.P
        n = [nat(s, d, x) for (d, _), x in zip(F, t)]
        o = (lambda x: x) if sgn(a) == 1 else (lambda x: SW[x])
        so = o(s)
        maj = [i for i, (_, r) in enumerate(F) if r != 'min']
        mn = [i for i, (_, r) in enumerate(F) if r == 'min']
        opts = [(n, Fr(1))]
        if len(maj) == 2 and n[maj[0]] and n[maj[1]] and so in (2, 3):
            d, dl = (P['d10'], P['dl10']) if so == 2 else (P['d11'], P['dl11'])
            i, j = maj
            ti, tj = int(o(t[i]) == 2), int(o(t[j]) == 2)
            pi_, pj_ = d + dl * (ti - tj), d + dl * (tj - ti)
            if 'oo10' in P:   # pair-type thinning (publish-only probabilities by child types)
                sfx = '10' if so == 2 else '11'
                oo, tt, to, ot = (P[n_ + sfx] for n_ in ('oo', 'tt', 'to', 'ot'))
                pi_, pj_ = {(0, 0): (oo, oo), (1, 1): (tt, tt), (1, 0): (to, ot), (0, 1): (ot, to)}[(ti, tj)]
            y1 = list(n); y1[j] = 0
            y2 = list(n); y2[i] = 0
            opts = [(n, 1 - pi_ - pj_), (y1, pi_), (y2, pj_)]
        elif len(maj) == 2 and n[maj[0]] and n[maj[1]] and so == 1 and P['dw'] != 0:
            i, j = maj
            y1 = list(n); y1[j] = 0
            y2 = list(n); y2[i] = 0
            opts = [(n, 1 - 2 * P['dw']), (y1, P['dw']), (y2, P['dw'])]
        if len(maj) == 1 and so in (2, 3) and n[maj[0]] and o(t[maj[0]]) != 2:
            e = P['e10'] if so == 2 else P['e11']
            if e != 0:
                y0 = list(n); y0[maj[0]] = 0
                opts = [(n, 1 - e), (y0, e)]
        res = []
        for y, pr in opts:
            r = Fr(1)
            if len(maj) == 2 and len(mn) == 1 and y[mn[0]] == 1 and o(t[mn[0]]) == 1:
                c = y[maj[0]] + y[maj[1]]
                key = {1: ('w', 'h'), 2: ('wb', 'hb'), 0: ('w0', 'h0')}[c][0 if so == 1 else 1]
                r = P[key]
            res.append((tuple(y), pr * r))
            if r != 1:
                y0 = list(y); y0[mn[0]] = 0
                res.append((tuple(y0), pr * (1 - r)))
        return [(y, pr) for y, pr in res if pr != 0]


def main(path):
    C = json.load(open(path))
    q = Fr(C['q']); p = 1 - q
    pi = [q * q, q * p, p * q, p * p]
    K = Kern(C['kernel'])
    P = K.P
    for d, dl in ((P['d10'], P['dl10']), (P['d11'], P['dl11'])):
        assert 0 <= dl <= d and 2 * d <= 1
    assert 0 <= 2 * P['dw'] <= 1
    if 'oo10' in P:
        for sfx in ('10', '11'):
            oo, tt, to, ot = (P[n_ + sfx] for n_ in ('oo', 'tt', 'to', 'ot'))
            assert min(oo, tt, to, ot) >= 0 and 2 * oo <= 1 and 2 * tt <= 1 and to + ot <= 1
    for k in ('w', 'h', 'wb', 'hb', 'w0', 'h0', 'e10', 'e11'):
        assert 0 <= P[k] <= 1
    assert 0 < q < 1
    V = {k: (Fr(C['cavity'][k][0]), Fr(C['cavity'][k][1])) for k in ('maj', 'min')}
    poly = {k: [tuple(Fr(x) for x in g) for g in C['cones'][k]] for k in ('maj', 'min')}

    def orient(a, vec3):
        """oriented 3-vector on (01,10,11) -> absolute 4-vector (index 0 = state 00, value 0)."""
        v = [Fr(0), vec3[0], vec3[1], vec3[2]]
        if sgn(a) == 1:
            return v
        return [v[SW[s]] for s in range(4)]

    def unorient(a, v4):
        if sgn(a) == -1:
            v4 = [v4[SW[s]] for s in range(4)]
        return (v4[1], v4[2], v4[3])

    # ---- polygon membership (2D projective, exact) ----
    def proj(v):
        S = v[0] + v[1] + v[2]
        assert S > 0
        return (v[0] / S, v[1] / S)

    def exact_hull(pts):
        """counter-clockwise convex hull (exact, monotone chain); the cone generated by the certificate
        vectors is exactly the cone over this polygon."""
        P = sorted(set(pts))

        def cr(o, a_, b_):
            return (a_[0] - o[0]) * (b_[1] - o[1]) - (a_[1] - o[1]) * (b_[0] - o[0])
        lo, up = [], []
        for x in P:
            while len(lo) >= 2 and cr(lo[-2], lo[-1], x) <= 0:
                lo.pop()
            lo.append(x)
        for x in reversed(P):
            while len(up) >= 2 and cr(up[-2], up[-1], x) <= 0:
                up.pop()
            up.append(x)
        return lo[:-1] + up[:-1]

    for k in poly:
        for g in poly[k]:
            assert min(g) >= 0 and sum(g) > 0
    PP = {k: exact_hull([proj(g) for g in poly[k]]) for k in poly}
    for k in PP:
        assert len(PP[k]) >= 3

    def inside(k, v):
        x = proj(v)
        pts = PP[k]
        worst = None
        for i in range(len(pts)):
            a_, b_ = pts[i], pts[(i + 1) % len(pts)]
            c = (b_[0] - a_[0]) * (x[1] - a_[1]) - (b_[1] - a_[1]) * (x[0] - a_[0])
            worst = c if worst is None or c < worst else worst
        return worst

    ones = (Fr(1), Fr(1), Fr(1))
    for k in poly:
        assert inside(k, ones) >= 0, 'ones not in cone ' + k

    def child_kind(a, d):
        return 'maj' if sgn(d) == sgn(a) else 'min'

    # generators (absolute 4-vectors) of down-messages for a success child in direction d of a vertex with arrival a
    def dgens(a, d):
        return [orient(d, g) for g in poly[child_kind(a, d)]]

    # T[(a, F, y)][s][t-tuple] = prod pi(t) * K(y | s, t)
    cacheT = {}

    def tens(a, F):
        key = (a, tuple(F))
        if key in cacheT:
            return cacheT[key]
        res = {}
        for s in (1, 2, 3):
            for t in product(range(4), repeat=len(F)):
                w = Fr(1)
                for x in t:
                    w *= pi[x]
                if a is None:
                    laws = [(tuple(nat(s, d, x) for (d, _), x in zip(F, t)), Fr(1))]
                else:
                    laws = K.law(a, s, F, t)
                for y, pr in laws:
                    res.setdefault(y, {}).setdefault(s, {})
                    res[y][s][t] = res[y][s].get(t, 0) + w * pr
        cacheT[key] = res
        return res

    def contract(Ty_s, msgs):
        """sum_t T[t] prod_i msgs[i][t_i]"""
        return sum(val * _prod(msgs[i][x] for i, x in enumerate(t)) for t, val in Ty_s.items())

    stats = {'cone_images': 0, 'cavity_images': 0, 'dom_checks': 0}
    min_cone = None

    # ---- (1) cone invariance ----
    for a in range(4):
        for kind in ('maj', 'min'):
            for F in patterns(a, kind):
                T = tens(a, F)
                for y, Ty in T.items():
                    choices = []
                    for (d, _), yy in zip(F, y):
                        choices.append(dgens(a, d) if yy else [[Fr(1)] * 4])
                    for msgs in product(*choices):
                        v4 = [Fr(0)] + [contract(Ty.get(s, {}), msgs) for s in (1, 2, 3)]
                        v3 = unorient(a, v4)
                        if sum(v3) == 0:
                            continue
                        c = inside(kind, v3)
                        stats['cone_images'] += 1
                        min_cone = c if min_cone is None or c < min_cone else min_cone
                        assert c >= 0, ('cone not invariant', a, kind, F, y, float(c), [float(z) for z in proj(v3)], [[float(z) for z in pt] for pt in PP[kind]])

    # ---- cavity posteriors ----
    def cav_vec(a, v):
        """absolute 4-vector of the cavity posterior of a vertex with arrival a and parameter v."""
        return orient(a, (q, q * v, p))

    def parent_cavities(a_c, kc):
        if kc == 'rc':
            return [cav_vec(a_c, Fr(1))]
        return [cav_vec(a_c, V[kc][0]), cav_vec(a_c, V[kc][1])]

    D1 = {}

    def depth1(a, d):
        """finite set of down-messages of an expanded child (arrival d) whose own children are unexpanded."""
        key = (d, child_kind(a, d))
        if key not in D1:
            out = []
            for F in patterns(d, key[1]):
                for y, Ty in tens(d, F).items():
                    msgs = [[Fr(1)] * 4] * len(F)
                    out.append([Fr(0)] + [contract(Ty.get(s, {}), msgs) for s in (1, 2, 3)])
            D1[key] = out
        return D1[key]

    def cavity_images(a, refined):
        """all cavity posteriors (absolute 4-vectors over s_b) of a vertex b with arrival a, nonroot parent."""
        out = []
        for a_c in range(4):
            if a == (a_c + 2) % 4:
                continue
            kb = child_kind(a_c, a)
            for kc in ('rc', 'maj', 'min'):
                for F in patterns(a_c, 'maj' if kc == 'rc' else kc):
                    dirs = [d for d, _ in F]
                    if a not in dirs:
                        continue
                    bi = dirs.index(a)
                    for y, Ty in tens(a_c, F).items():
                        if not y[bi]:
                            continue
                        choices = []
                        for i, ((d, _), yy) in enumerate(zip(F, y)):
                            if i == bi:
                                choices.append([None])
                            elif not yy or (refined and i > bi):
                                choices.append([[Fr(1)] * 4])
                            elif refined:
                                choices.append(depth1(a_c, d))
                            else:
                                choices.append(dgens(a_c, d))
                        for Pc in parent_cavities(a_c, kc):
                            for msgs in product(*choices):
                                vb = [Fr(0)] * 4
                                for sc in (1, 2, 3):
                                    if Pc[sc] == 0:
                                        continue
                                    for t, val in Ty.get(sc, {}).items():
                                        m = val * Pc[sc]
                                        for i, x in enumerate(t):
                                            if i != bi:
                                                m *= msgs[i][x]
                                        vb[t[bi]] += m
                                out.append((kb, vb))
        return out

    # ---- (2) cavity invariance ----
    min_cav = None
    for a in range(4):
        for kb, vb in cavity_images(a, False):
            stats['cavity_images'] += 1
            o = unorient(a, vb)
            assert vb[0] == 0
            assert o[2] * q == o[0] * p, 'P11/P01 != p/q'
            v = o[1] / o[0]
            lo, hi = V[kb]
            gap = min(v - lo, hi - v)
            min_cav = gap if min_cav is None or gap < min_cav else min_cav
            assert lo <= v <= hi, ('cavity not invariant', a, kb, float(v))

    # ---- (3) domination ----
    ups = {}

    def upsets(n):
        if n not in ups:
            pts = list(product((0, 1), repeat=n))
            res = []
            for mask in range(1, (1 << len(pts)) - 1):
                S = {pts[i] for i in range(len(pts)) if mask >> i & 1}
                if all(tuple(max(x, z) for x, z in zip(u, w)) in S for u in S for w in pts):
                    res.append(S)
            ups[n] = res
        return ups[n]

    min_dom = None
    worst = None
    for a in range(4):
        cases = [('maj', cav_vec(a, Fr(1)))]          # root child, own fresh patterns as 'maj'
        cases += [(kb, vb) for kb, vb in cavity_images(a, True)]
        for kb, vb in cases:
            Z = vb[1] + vb[2] + vb[3]
            for F in patterns(a, kb):
                n = len(F)
                if n == 0:
                    continue
                T = tens(a, F)
                law = {y: sum(vb[s] * sum(Ty.get(s, {}).values()) for s in (1, 2, 3)) / Z
                       for y, Ty in T.items()}
                for B in upsets(n):
                    g = sum(law.get(y, 0) for y in B) - sum(q ** sum(y) * p ** (n - sum(y)) for y in B)
                    stats['dom_checks'] += 1
                    if min_dom is None or g < min_dom:
                        min_dom, worst = g, (a, kb, [r for _, r in F], sorted(B))
    assert min_dom > 0, ('domination fails', float(min_dom), worst)

    # ---- (4) root: pinned 11, four children succeed independently w.p. 1-q^2 ----
    assert 1 - q * q >= q

    out = {'valid': True, 'q': str(q), 'lower_bound': float(q),
           'min_domination_margin': str(min_dom), 'min_domination_margin_float': float(min_dom),
           'worst_case': str(worst), 'min_cone_slack': float(min_cone), 'min_cavity_slack': float(min_cav),
           'counts': stats}
    print(json.dumps(out, indent=1))


def _prod(it):
    r = Fr(1)
    for x in it:
        r *= x
    return r


if __name__ == '__main__':
    if not __debug__:
        sys.exit('run without -O')
    main(sys.argv[1])
