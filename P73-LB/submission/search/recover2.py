"""Exact reconstruction of an xi-split certificate from a numerical IPM solution (pickle from run2.py).
All coefficients are handled in 'scaled' units: a coefficient of monomial t is q * sqrt(rad(t)), q rational,
rad(t) in {1,2,3,6} by the parities of X2- and X3-factors.  Output: JSON for verify/verify_xi.py."""
import sys, json, math, pickle, hashlib
from fractions import Fraction as Fr
from collections import defaultdict
import numpy as np, scipy.linalg as la, scipy.sparse as sp
import split2 as S

RADV = (1, 2, 3, 6)
def rad(m):
    return (1 if (m.count(6) + m.count(7)) % 2 else 0) + (2 if (m.count(10) + m.count(11)) % 2 else 0)

def ired(m):
    """exact integer red(): canonical monomial -> int coefficient"""
    return [(t, int(round(w))) for t, w in S.red(tuple(sorted(m)))]

def Lexact(m):
    """L_x applied to sqrt(rad(m)) * m ; returns dict canonical t -> rational q with term = q*sqrt(rad(t))"""
    v = defaultdict(Fr)
    rm = rad(m)
    for j, i in enumerate(m):
        if i >= 12: continue
        k = i // 4 + 1
        sg = -1 if i % 4 < 2 else 1
        u = 12 + int((i % 2 == 0) == (sg < 0))
        a = tuple(sorted(m[:j] + (i ^ 2,) + m[j + 1:] + (u,)))
        g = 1
        if k == 2 and (rm & 1): g = 2
        if k == 3 and (rm & 2): g = 3
        for t, w in ired(a):
            v[t] += Fr(sg * g * w, 2)
    return {t: q for t, q in v.items() if q}

def cexact(m, nsec=3):
    v = defaultdict(Fr)
    for pair, wt in ((2, 3), Fr(3, 8)), ((6, 7), Fr(3, 8)), ((10, 11), Fr(1, 8)):
        for t, w in ired(m + pair):
            v[t] += wt * w
    return v

def xi(t, p): return tuple(sorted(t + (S.XI,) * p))

def rnd(x, P=40): return Fr(round(x * (1 << P)), 1 << P)

def main(pk, out, P=40, eps_n=Fr(1, 10**9)):
    D = pickle.load(open(pk, 'rb'))
    nsec, d, St = D['nsec'], D['d'], D['St']
    args = D['args']; Uq = Fr(args[3]); Jspec = args[4]
    if Jspec == 'zhao':
        knots = [Uq * x for x in (Fr(0), Fr(1, 36), Fr(1, 3), Fr(2, 3), Fr(35, 36), Fr(1))]
    else:
        assert Jspec.startswith('g:'); knots = [Uq * Fr(x) for x in Jspec[2:].split(',')]
    J = len(knots) - 1
    B0 = S.words(d, nsec); B1 = S.words(d - 1, nsec)
    span = S.prods(B0) | S.prods(B1, loc=True)
    assert S.storages(span, nsec, int(args[6]), int(args[5])) == St
    # rebuild index maps exactly as split2.build
    wid = {}
    for j in range(1, J + 1):
        for s in St: wid[(j, s)] = len(wid)
    wid["n"] = len(wid)
    red_ids = {}; expr = {}
    for j in range(1, J + 1):
        for s_ in St:
            p, m = s_
            if j > 1 and p == 0:
                e = defaultdict(float)
                for (q, mm) in St:
                    if mm == m:
                        for kk, vv in expr[(j - 1, (q, mm))].items(): e[kk] += vv
                expr[(j, s_)] = dict(e)
            else:
                red_ids[(j, s_)] = len(red_ids); expr[(j, s_)] = {red_ids[(j, s_)]: 1.0}
    red_ids["n"] = len(red_ids)
    w = D['w']; assert len(w) == len(red_ids)
    rkey = {v: k for k, v in red_ids.items()}
    # 1. scaled rational reduced variables (excluding n)
    q = {}
    for k, i in red_ids.items():
        if k == "n": continue
        (j, (p, m)) = k
        q[i] = rnd(w[i] / math.sqrt(RADV[rad(m)]), P)
    # 2. exact ff1 cancellation: for every cell j and power p, coefficient of each ff==1 moment of L_x V_j vanishes
    Lc = {m: Lexact(m) for (_, m) in St}
    rows = defaultdict(lambda: defaultdict(Fr))
    for j in range(1, J + 1):
        for s_ in St:
            p, m = s_
            for t, c in Lc[m].items():
                if S.ff(t) == 1:
                    for kk, vv in expr[(j, s_)].items():
                        rows[(j, p, t)][kk] += c * int(vv)
    rows = [{k: v for k, v in r.items() if v} for r in rows.values()]
    rows = [r for r in rows if r]
    print("ff1 constraint rows", len(rows), flush=True)
    basis = {}
    for row in rows:
        t = dict(row)
        for i, u in basis.items():
            if i in t:
                wv = t[i]
                for jj, y in u.items(): t[jj] = t.get(jj, 0) - wv * y
                t = {k: v for k, v in t.items() if v}
        if not t: continue
        i = max(t, key=lambda jj: (abs(t[jj]), jj))
        basis[i] = {k: v / t[i] for k, v in t.items()}
        # keep basis reduced w.r.t. new pivot
        for i2 in list(basis):
            if i2 != i and i in basis[i2]:
                wv = basis[i2][i]
                nb = dict(basis[i2])
                for jj, y in basis[i].items(): nb[jj] = nb.get(jj, 0) - wv * y
                basis[i2] = {k: v for k, v in nb.items() if v}
    for i, t in basis.items():
        q[i] = -sum((v * q[jj] for jj, v in t.items() if jj != i), Fr(0))
    for row in rows:
        assert sum(v * q[jj] for jj, v in row.items()) == 0
    print("ff1 exact; pivots", len(basis), "max change", max((abs(float(q[i]) - w[i] / math.sqrt(RADV[rad(rkey[i][1][1])])) for i in basis), default=0), flush=True)
    # full coefficients per cell: V_j = sum_{(p,m)} a * sqrt(rad m) * xi^p m (canonical world)
    V = {}
    for j in range(1, J + 1):
        for s_ in St:
            V[(j, s_)] = sum((q[kk] * int(vv) for kk, vv in expr[(j, s_)].items()), Fr(0))
    # 3. n exactly: terminal polynomials tau_j(xi) = V_j(xi, e) + n
    nnum = float(w[red_ids["n"]])
    def tpoly(j):
        c = defaultdict(Fr)
        for s_ in St:
            p, m = s_
            if S.ff(m): continue
            c[p] += V[(j, s_)] * (-1) ** sum(1 for i in m if 4 <= i < 8)
        return c
    n_ex = rnd(nnum, P) + eps_n
    v0 = sum((V[(1, s_)] for s_ in St if s_[0] == 0 and not S.ff(s_[1])), Fr(0))
    if -n_ex - v0 > Uq: n_ex = -Uq - v0   # spend slack above the ceiling on the terminal constants
    bound = min(-n_ex - v0, Uq)
    print("n", float(n_ex), "bound", float(bound), flush=True)
    # 4. Gram fitting per measure
    Zs = D['Z']; Ball = D['Ball']
    # Ball order in pickle: measures ordered; drift measure j: B0 blocks then B1 blocks; terminal blocks after
    idx = 0
    cells = []
    for j in range(1, J + 1):
        nb0, nb1 = len(B0), len(B1)
        Z0 = Zs[idx: idx + nb0]; Z1 = Zs[idx + nb0: idx + nb0 + nb1]; idx += nb0 + nb1
        assert all(len(z) == len(b) for z, b in zip(Z0, B0)) and all(len(z) == len(b) for z, b in zip(Z1, B1))
        # rhs (scaled rational) per canonical moment: c - L V_j - (c/W) dV/dxi
        Wj = knots[j] - knots[j - 1]
        rhs = defaultdict(Fr)
        for pair, wt in ((2, 3), Fr(3, 8)), ((6, 7), Fr(3, 8)), ((10, 11), Fr(1, 8)):
            rhs[pair] += wt
        for s_ in St:
            p, m = s_; a = V[(j, s_)]
            if not a: continue
            for t, c in Lc[m].items(): rhs[xi(t, p)] -= a * c
            if p:
                for t, c in cexact(m).items(): rhs[xi(t, p - 1)] -= a * c * p / Wj
        G0, G1 = fit_grams(B0, Z0, B1, Z1, rhs, tag=f"cell{j}")
        # terminal
        tz = Zs[len(Zs) - 2 * J + 2 * (j - 1): len(Zs) - 2 * J + 2 * (j - 1) + 2]
        tp = tpoly(j); tp[0] += n_ex
        _g = np.linspace(0, 1, 2001); _v = sum(float(v) * _g ** k for k, v in tp.items())
        print("term cell", j, "min", float(_v.min()), "at", float(_g[_v.argmin()]), "deg", max(tp), flush=True)
        T0, T1 = fit_terminal(tp, tz)
        # storage terms (true polynomial): canonical coefficient a*sqrt(rad m) on m: split onto m and conj(m)
        cells.append(dict(V=storage_json(j, St, V), drift0=G0, drift1=G1, term0=T0, term1=T1))
    cert = dict(kind="xi_split_exposure_certificate", sectors=3,
                knots=[[k.numerator, k.denominator] for k in knots],
                n=[n_ex.numerator, n_ex.denominator], bound=[bound.numerator, bound.denominator], cells=cells)
    data = (json.dumps(cert, separators=(",", ":")) + "\n").encode()
    open(out, 'wb').write(data)
    print("wrote", out, len(data), "bytes sha256", hashlib.sha256(data).hexdigest(), "bound", float(bound), bound)

def fieldval(qv, r):
    """q * sqrt(RADV[r]) as (Fraction-valued 4-vector)"""
    v = [Fr(0)] * 4; v[r] = qv; return v

def tojson_field(v, den):
    out = []
    for x in v:
        y = x * den; assert y.denominator == 1; out += [int(y), 0]
    return out

def storage_json(j, St, V):
    terms = {}
    for s_ in St:
        p, m = s_; a = V[(j, s_)]
        if not a: continue
        mono = xi(m, p); r = rad(m)
        if S.star(mono) == mono:
            terms[mono] = terms.get(mono, Fr(0)) + a
        else:
            terms[mono] = terms.get(mono, Fr(0)) + a / 2
            cm = S.star(mono); terms[cm] = terms.get(cm, Fr(0)) + a / 2
    den = math.lcm(*[t.denominator for t in terms.values()]) if terms else 1
    return dict(den=den, terms=[[list(mo), tojson_field(fieldval(a, rad(mo)), den)] for mo, a in sorted(terms.items())])

def entry_terms(a, b, loc):
    base = tuple(sorted(S.star(a) + b))
    acc = defaultdict(int)
    exs = [((), 1)] if not loc else [((S.XI,), 1), ((S.XI, S.XI), -1)]
    for ex, e in exs:
        for t, w in ired(base + ex): acc[t] += w * e
    return {t: w for t, w in acc.items() if w}

def fit_grams(B0, Z0, B1, Z1, rhs, tag="", margin=None, P=48):
    """find exact rational scaled Gram entries q_e (entry value q_e*sqrt(rad)) with sum M q = rhs, near IPM Z"""
    ents = []   # (block id, i, l, terms dict, loc)
    zf = []
    for loc, blocks, Zb in ((False, B0, Z0), (True, B1, Z1)):
        for bi, (b, Z) in enumerate(zip(blocks, Zb)):
            for i in range(len(b)):
                for l in range(i + 1):
                    tm = entry_terms(b[i], b[l], loc)
                    mult = 1 if i == l else 2
                    r0 = {rad(t) for t in tm}
                    assert len(r0) <= 1
                    rr = r0.pop() if r0 else 0
                    ents.append((loc, bi, i, l, {t: w * mult for t, w in tm.items()}, rr))
                    zf.append(Z[i, l] / math.sqrt(RADV[rr]))
    zf = np.array(zf)
    mom = sorted(set(t for e in ents for t in e[4]) | set(t for t, v in rhs.items() if v))
    mi = {t: k for k, t in enumerate(mom)}
    for t, v in rhs.items():
        if v and not any(True for _ in [0]) : pass
    R_, C_, V_ = [], [], []
    for k, e in enumerate(ents):
        for t, wv in e[4].items(): R_.append(k); C_.append(mi[t]); V_.append(wv)
    M = sp.csr_matrix((V_, (R_, C_)), shape=(len(ents), len(mom)), dtype=float)
    b = np.array([float(rhs.get(t, 0)) for t in mom])
    act = np.asarray(M.getnnz(axis=0) > 0)
    for t in mom:
        if not act[mi[t]]:
            assert rhs.get(t, 0) == 0, (tag, "rhs on moment without Gram entry", t, rhs.get(t))
    # least-squares projection in floats
    G = (M.T @ M).toarray(); G[~act, ~act] = 1.0
    cf = la.cho_factor(G, check_finite=False)
    z = zf.copy()
    for _ in range(3):
        z += M @ la.cho_solve(cf, b - M.T @ z, check_finite=False)
    print(tag, "entries", len(ents), "moments", len(mom), "float residual", float(np.max(abs(b - M.T @ z))), "move", float(np.max(abs(z - zf))), flush=True)
    # exact: rounding + triangular pivot correction
    qz = [rnd(float(x), P) for x in z]
    Rs = defaultdict(Fr)
    for t, v in rhs.items():
        if v: Rs[t] += v
    for k, e in enumerate(ents):
        if qz[k]:
            for t, wv in e[4].items(): Rs[t] -= wv * qz[k]
    # pivot: entry whose leading term is t, prefer diagonal
    order_key = lambda t: (S.ff(t), t)
    piv = {}
    for k, e in enumerate(ents):
        lt = max(e[4], key=order_key) if e[4] else None
        if lt is None: continue
        if lt not in piv or (e[2] == e[3] and ents[piv[lt]][2] != ents[piv[lt]][3]):
            piv[lt] = k
    for t in sorted(mom, key=order_key, reverse=True):
        r = Rs.get(t, 0)
        if not r: continue
        assert t in piv, (tag, "no pivot for moment", t)
        k = piv[t]; e = ents[k]
        delta = r / e[4][t]
        qz[k] += delta
        for t2, wv in e[4].items(): Rs[t2] -= wv * delta
    assert all(v == 0 for v in Rs.values())
    # assemble blocks, factor for PD witness
    out0, out1 = [], []
    k = 0
    for loc, blocks, outl in ((False, B0, out0), (True, B1, out1)):
        for b in blocks:
            n = len(b)
            Q = [[None] * (i + 1) for i in range(n)]
            radm = [[0] * (i + 1) for i in range(n)]
            for i in range(n):
                for l in range(i + 1):
                    e = ents[k]; assert e[2] == i and e[3] == l
                    Q[i][l] = qz[k]; radm[i][l] = e[5]; k += 1
            den = math.lcm(*[x.denominator for row in Q for x in row])
            lower = [[tojson_field(fieldval(Q[i][l], radm[i][l]), den) for l in range(i + 1)] for i in range(n)]
            Mf = np.zeros((n, n))
            for i in range(n):
                for l in range(i + 1):
                    Mf[i, l] = Mf[l, i] = float(Q[i][l]) * math.sqrt(RADV[radm[i][l]])
            lam = np.linalg.eigvalsh(Mf)[0]
            if lam <= 0:
                raise ValueError((tag, "Gram not PD after fit", lam, n))
            L = np.linalg.cholesky(Mf - np.eye(n) * lam * 0.5)
            LG = 2 ** 52
            fac = [[int(round(float(x) * LG)) for x in row[: i + 1]] for i, row in enumerate(L)]
            outl.append(dict(basis=[[list(m), 0] for m in b], den=den, lower=lower, factor=dict(den=LG, lower=fac)))
    return out0, out1

def term_start(tp, t0, t1):
    """fresh float Grams for tau(xi) = a*G0 a + xi(1-xi) b*G1 b, maximizing the smaller min-eigenvalue"""
    from scipy.optimize import minimize
    deg = 2 * (t0 - 1)
    idx = [(0, i, l) for i in range(t0) for l in range(i + 1)] + [(1, i, l) for i in range(t1) for l in range(i + 1)]
    A = np.zeros((deg + 1, len(idx)))
    for c, (g, i, l) in enumerate(idx):
        m = 1 if i == l else 2
        if g == 0: A[i + l, c] += m
        else: A[i + l + 1, c] += m; A[i + l + 2, c] -= m
    b = np.array([float(tp.get(k, 0)) for k in range(deg + 1)])
    x0 = np.linalg.lstsq(A, b, rcond=None)[0]
    N = la.null_space(A)
    def mats(y):
        x = x0 + N @ y; G0 = np.zeros((t0, t0)); G1 = np.zeros((t1, t1))
        for c, (g, i, l) in enumerate(idx):
            G = G0 if g == 0 else G1; G[i, l] = G[l, i] = x[c]
        return G0, G1
    f = lambda y: -min(np.linalg.eigvalsh(G)[0] for G in mats(y) if len(G))
    best = None
    for s_ in range(8):
        y0 = np.random.default_rng(s_).normal(size=N.shape[1]) * 0.1
        r = minimize(f, y0, method="Nelder-Mead", options=dict(maxiter=20000, xatol=1e-12, fatol=1e-14))
        if best is None or r.fun < best.fun: best = r
    G0, G1 = mats(best.x)
    print("term start min eig", -best.fun, flush=True)
    return G0, G1

def fit_terminal(tp, tz):
    """univariate: tau(xi) = a* T0 a + xi(1-xi) b* T1 b with words xi^k; exact via same pivot method"""
    deg = max(k for k, v in tp.items() if v) if any(tp.values()) else 0
    t0 = deg // 2 + 1; t1 = max(deg, 2) // 2
    G0, G1 = term_start(tp, t0, t1)
    B0 = [[(S.XI,) * k for k in range(t0)]]; B1 = [[(S.XI,) * k for k in range(t1)]]
    rhs = defaultdict(Fr)
    for k, v in tp.items():
        if v: rhs[(S.XI,) * k] += v
    return fit_grams(B0, [G0], B1, [G1], rhs, tag="term")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
