"""Float prototype: invariant-cone belief propagation for the van den Berg-Ermakov exploration with
publication kernels (thinning).  Not a proof; used to locate thresholds before exact certification.

States s in 0..3 = (u<<1)|l : 0=00, 1=01, 2=10, 3=11.  Column sites open w.p. p each.
Directions: 0=+e1, 1=+e2, 2=-e1, 3=-e2.  E(s,t) = u_s u_t | l_s l_t | u_s l_t for the forward edge s -> s+e_i.
"""
import itertools, sys
import numpy as np

U = lambda s: s >> 1
L = lambda s: s & 1
SWAP = [0, 2, 1, 3]
NE = [1, 2, 3]
MISSING = True


def E(s, t):
    return (U(s) & U(t)) | (L(s) & L(t)) | (U(s) & L(t))


def nat(sx, d, t):
    return E(sx, t) if d in (0, 1) else E(t, sx)


def sign(d):
    return 1 if d in (0, 1) else -1


def opp(d):
    return (d + 2) % 4


def slots(a):
    """slot directions of a vertex reached by arrival a (None = root), labelled."""
    if a is None:
        return [0, 1, 2, 3]
    return [d for d in range(4) if d != opp(a)]


def role(a, d):
    if sign(d) != sign(a):
        return 'min'
    return 'str' if d == a else 'bnd'


def order_key(a, d):
    # sibling order used for expansion: bend, straight, minority (LtS); root: +e1,+e2,-e1,-e2
    if a is None:
        return d
    return {'bnd': 0, 'str': 1, 'min': 2}[role(a, d)]


def fresh_patterns(a, kind):
    """allowed fresh-slot subsets (as sorted tuples in expansion order)."""
    sl = sorted(slots(a), key=lambda d: order_key(a, d))
    out = []
    for r in range(len(sl) + 1):
        for F in itertools.combinations(sl, r):
            if MISSING and kind == 'min' and any(role(a, d) == 'bnd' for d in F):
                continue  # missing-neighbour lemma
            out.append(F)
    return out


class Kernel:
    """LtS-type publication kernel. params: d, delta, w, h (+ generalisations)."""

    def __init__(self, d=0.0, delta=0.0, w=1.0, h=1.0):
        self.d, self.delta, self.w, self.h = d, delta, w, h

    def law(self, a, s, F, t):
        """list of (published tuple aligned with F, prob) given sender arrival a, state s, children states t."""
        n = [nat(s, dd, tt) for dd, tt in zip(F, t)]
        if a is None:
            return [(tuple(n), 1.0)]
        sg = sign(a)
        o = (lambda x: x) if sg == 1 else (lambda x: SWAP[x])
        so = o(s)
        maj = [i for i, dd in enumerate(F) if role(a, dd) != 'min']
        mn = [i for i, dd in enumerate(F) if role(a, dd) == 'min']
        opts = [(list(n), 1.0)]
        if len(maj) == 2 and n[maj[0]] and n[maj[1]] and so in (2, 3):
            i, j = maj
            ti, tj = int(o(t[i]) == 2), int(o(t[j]) == 2)
            pi_ = self.d + self.delta * (ti - tj)
            pj_ = self.d + self.delta * (tj - ti)
            a1 = list(n); a1[j] = 0
            a2 = list(n); a2[i] = 0
            opts = [(list(n), 1 - pi_ - pj_), (a1, pi_), (a2, pj_)]
        res = []
        for y, pr in opts:
            if pr == 0:
                continue
            if len(maj) == 2 and len(mn) == 1 and (y[maj[0]] + y[maj[1]]) == 1 and y[mn[0]] == 1 \
                    and o(t[mn[0]]) == 1:
                r = self.w if so == 1 else self.h
                y0 = list(y); y0[mn[0]] = 0
                res.append((tuple(y), pr * r))
                if r < 1:
                    res.append((tuple(y0), pr * (1 - r)))
            else:
                res.append((tuple(y), pr))
        return res


class Model:
    def __init__(self, p, ker):
        self.p, self.q = p, 1 - p
        self.ker = ker
        q = self.q
        self.pi = np.array([q * q, q * p, p * q, p * p])
        self.T = {}  # (a, F) -> {y: tensor[s, t1..tk]}

    def tensors(self, a, F):
        key = (a, F)
        if key in self.T:
            return self.T[key]
        k = len(F)
        res = {}
        for s in range(4):
            for t in itertools.product(range(4), repeat=k):
                w = np.prod([self.pi[x] for x in t]) if k else 1.0
                for y, pr in self.ker.law(a, s, F, t):
                    if y not in res:
                        res[y] = np.zeros((4,) + (4,) * k)
                    res[y][(s,) + t] += w * pr
        self.T[key] = res
        return res


def normalize(v):
    s = v[1:].sum()
    return v / s


def hull(vs, tol=1e-13):
    """extreme rays of cone of nonneg 4-vectors restricted to nonempty coords (index 1..3); returns list."""
    pts = {}
    for v in vs:
        s = v[1] + v[2] + v[3]
        if s <= 0:
            continue
        x, y = v[1] / s, v[2] / s
        pts[(round(x, 14), round(y, 14))] = np.array([0.0, x, y, 1 - x - y])
    P = sorted(pts)
    if len(P) <= 2:
        return [pts[k] for k in P]

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lo, up = [], []
    for pt in P:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], pt) <= tol:
            lo.pop()
        lo.append(pt)
    for pt in reversed(P):
        while len(up) >= 2 and cross(up[-2], up[-1], pt) <= tol:
            up.pop()
        up.append(pt)
    return [pts[k] for k in lo[:-1] + up[:-1]]


def contract(Tn, gens_list):
    """Tn: tensor [s, t1..tk]; gens_list: k arrays (g_i x 4). returns (prod g_i, 4) array of vectors over s."""
    X = np.moveaxis(Tn, 0, -1)[None, ...]  # (1, t1..tk, s)
    for G in gens_list:
        X = np.tensordot(X, G, axes=([1], [1]))  # (n, t_rest..., s, g)
        X = np.moveaxis(X, -1, 1)
        X = X.reshape((-1,) + X.shape[2:])
    return X


ONES = np.ones(4)


def iterate_D(m, maxit=200, verbose=False):
    kinds = ['maj', 'min']
    D = {(a, k): [ONES.copy()] for a in range(4) for k in kinds}
    for it in range(maxit):
        new = {}
        for (a, k) in D:
            vecs = list(D[(a, k)])
            for F in fresh_patterns(a, k):
                Ts = m.tensors(a, F)
                for y, Tn in Ts.items():
                    gl = []
                    for dd, yy in zip(F, y):
                        if yy:
                            ck = 'maj' if sign(dd) == sign(a) else 'min'
                            G = np.array(D[(dd, ck)])
                        else:
                            G = ONES[None, :].copy()
                        gl.append(G)
                    vs = contract(Tn, gl)
                    vecs.extend(list(vs))
            new[(a, k)] = hull(vecs)
        # convergence: compare hull sizes / max displacement
        diff = 0
        for key in D:
            A = np.array(D[key]); B = np.array(new[key])
            if A.shape != B.shape:
                diff = 1; break
            diff = max(diff, np.abs(A - B).max())
        D = new
        if verbose:
            print(it, {k: len(v) for k, v in D.items()}, diff)
        if diff < 1e-13:
            break
    return D


def iterate_P(m, D, maxit=300, verbose=False):
    # P[(a,k)]: cavity posterior (incl. prior) of a vertex with arrival a, kind k in {rc, maj, min}
    P = {}
    for a in range(4):
        P[(a, 'rc')] = hull(_cav(m, D, [np.array([0, 0, 0, 1.0])], None, 'maj', a, False))
    for a in range(4):
        P[(a, 'maj')] = []
        P[(a, 'min')] = []
    for it in range(maxit):
        new = {}
        for a in range(4):
            for k in ('maj', 'min'):
                vecs = list(P[(a, k)])
                for a_c in range(4):
                    if a == opp(a_c):
                        continue
                    kk = 'maj' if sign(a) == sign(a_c) else 'min'
                    if kk != k:
                        continue
                    for kc in ('rc', 'maj', 'min'):
                        if not P[(a_c, kc)]:
                            continue
                        vecs.extend(_cav(m, D, P[(a_c, kc)], a_c, 'maj' if kc == 'rc' else kc, a, False))
                new[(a, k)] = hull(vecs)
        for a in range(4):
            new[(a, 'rc')] = P[(a, 'rc')]
        diff = 0
        for key in P:
            A = np.array(P[key]); B = np.array(new[key])
            if A.shape != B.shape:
                diff = 1; break
            if A.size:
                diff = max(diff, np.abs(A - B).max())
        P = new
        if verbose:
            print('P', it, {k: len(v) for k, v in P.items()}, diff)
        if diff < 1e-13:
            break
    return P


def _cav(m, D, Pc_list, a_c, kc, b_dir, refined, D1loc=None):
    vecs = []
    pats = [F for F in fresh_patterns(a_c, kc) if b_dir in F]
    for F in pats:
        Ts = m.tensors(a_c, F)
        bi = F.index(b_dir)
        for y, Tn in Ts.items():
            if not y[bi]:
                continue
            gl = []
            for i, (dd, yy) in enumerate(zip(F, y)):
                if i == bi:
                    continue
                ck = 'maj' if sign(dd) == sign(a_c) else 'min'
                if not yy:
                    gl.append(ONES[None, :].copy())
                elif refined and i > bi:
                    gl.append(ONES[None, :].copy())
                elif refined and i < bi and D1loc is not None:
                    gl.append(np.array(D1loc[(dd, ck)]))
                else:
                    gl.append(np.array(D[(dd, ck)]))
            Tb = np.moveaxis(Tn, 1 + bi, -1)
            for Pc in Pc_list:
                X = np.tensordot(Pc, Tb, axes=([0], [0]))[None, ...]
                for G in gl:
                    X = np.tensordot(X, G, axes=([1], [1]))
                    X = np.moveaxis(X, -1, 1)
                    X = X.reshape((-1,) + X.shape[2:])
                vecs.extend(list(X))
    return vecs


def upsets(n):
    pts = list(itertools.product((0, 1), repeat=n))
    res = []
    for mask in range(1, 2 ** len(pts) - 1):
        S = [pts[i] for i in range(len(pts)) if (mask >> i) & 1]
        Ss = set(S)
        ok = all(tuple(max(x, y) for x, y in zip(a, b)) in Ss for a in S for b in pts)
        if ok:
            res.append(Ss)
    return res


UPS = {n: upsets(n) for n in range(1, 4)}


def dom_margin(m, a, kind, Pvecs):
    """min over fresh patterns, upsets, cone rays of normalized margin."""
    worst = (1e9, None)
    for F in fresh_patterns(a, kind):
        k = len(F)
        if k == 0:
            continue
        Ts = m.tensors(a, F)
        # nu_s(y) = sum_t T[s,t]
        nu = {y: Tn.reshape(4, -1).sum(1) for y, Tn in Ts.items()}
        for Pv in Pvecs:
            Z = Pv[1:].sum()
            law = {y: float(Pv @ v) / Z for y, v in nu.items()}
            for B in UPS[k]:
                val = sum(law.get(y, 0) for y in B) - sum(m.q ** sum(y) * m.p ** (k - sum(y)) for y in B)
                if val < worst[0]:
                    worst = (val, (F, tuple(sorted(B)), Pv))
    return worst


def analyse(p, ker, refined=True, verbose=False):
    m = Model(p, ker)
    D = iterate_D(m, verbose=verbose)
    P = iterate_P(m, D, verbose=verbose)
    D1 = None
    if refined:
        # depth-1 sibling messages: expanded, all children unexpanded
        D1 = {}
        for a in range(4):
            for k in ('maj', 'min'):
                vecs = [ONES.copy()]
                for F in fresh_patterns(a, k):
                    for y, Tn in m.tensors(a, F).items():
                        gl = [ONES[None, :].copy() for _ in F]
                        vecs.extend(list(contract(Tn, gl)))
                D1[(a, k)] = hull(vecs)
    worst = (1e9, None)
    for a in range(4):
        for k in ('rc', 'maj', 'min'):
            if k == 'rc':
                Pv = P[(a, 'rc')]
                kk = 'maj'
            else:
                kk = k
                if refined:
                    vecs = []
                    for a_c in range(4):
                        if a == opp(a_c):
                            continue
                        if ('maj' if sign(a) == sign(a_c) else 'min') != k:
                            continue
                        for kc in ('rc', 'maj', 'min'):
                            vecs.extend(_cav(m, D, P[(a_c, kc)], a_c, 'maj' if kc == 'rc' else kc, a, True, D1))
                    Pv = hull(vecs)
                else:
                    Pv = P[(a, k)]
            w = dom_margin(m, a, kk, Pv)
            if w[0] < worst[0]:
                worst = (w[0], (a, k) + (w[1],))
    # root step: 4 children of pinned 11 root, each succeeds w.p. 1-q^2 independently: fine if 1-q^2 >= q
    return worst, D, P


if __name__ == '__main__':
    p = float(sys.argv[1]) if len(sys.argv) > 1 else 0.4433
    for name, ker in [('natural', Kernel()),
                      ('LtS', Kernel(0.05712620, 0.05712620, None, None))]:
        pass
