"""Referee re-derivation for P87 (spin-2 H_0 = sum P^(4)), written from scratch.

Different method from the package (which uses numpy eigh + Weyl on the polar factor):
  1. P^(4) built from exact SymPy algebra: P4 = X(X+3)(X+5)(X+6)/2520, X = S1.S2 (Lagrange
     interpolation on the S.S spectrum {-6,-5,-3,0,4}); compared EXACTLY with the closed form
     sqrt(C(4,a1)C(4,a2)C(4,c1)C(4,c2))/C(8,a1+a2).
  2. Kernel lower bound by explicit integer vectors F = prod_bonds (z_p - z_q) * z^G, each checked
     EXACTLY (integer anti-diagonal sums) to be annihilated by every bond projector; independence by
     distinct lex-leading monomials (and rank mod p via python-flint).
  3. Upper part of spectrum: Sylvester inertia. Block-diagonalise H - gI with the Z2xZ2 symmetry
     (spin reversal a->4-a, site reflection) using signed orbit sums W (entries 0,+-1, exact), factor
     A = W^T (H - gI) W = lu d lu^T with LAPACK Bunch-Kaufman (scipy.linalg.ldl), count negative
     eigenvalues of d EXACTLY (Fractions on 2x2 pivots) and bound e >= ||lu d lu^T - A_exact||_2
     rigorously (residual + gamma_N rounding terms + entry errors). Weyl + Ostrowski then give
     lambda_{k+1}(H|block) >= g - e, where k = #neg(d). If sum_blocks #neg = exact kernel dim, the
     smallest nonzero eigenvalue of H (Sz=0, hence all SU(2) multiplets) is >= g - max e.
"""
import itertools, sys, time
from fractions import Fraction as Fr
from math import comb
import numpy as np, scipy.sparse as sp, scipy.linalg as sla
import sympy as sy
import mpmath

u = 2.0**-53
def gam(k): return k*u/(1-k*u)
b = [comb(4, a) for a in range(5)]

# ---------- 1. exact P4 -------------------------------------------------------------
def exact_P4():
    ms = [a-2 for a in range(5)]                      # basis index a = m + 2
    Sz = sy.diag(*ms)
    Sp = sy.zeros(5, 5)
    for a in range(4):                                # S+ |m> = sqrt(6 - m(m+1)) |m+1>
        m = ms[a]; Sp[a+1, a] = sy.sqrt(6 - m*(m+1))
    Sm = Sp.T
    kp = sy.kronecker_product
    X = kp(Sz, Sz) + (kp(Sp, Sm) + kp(Sm, Sp))/2
    I = sy.eye(25)
    P = sy.expand(X*(X+3*I)*(X+5*I)*(X+6*I)/2520)
    P = P.applyfunc(sy.nsimplify)
    assert sy.simplify(P*P - P) == sy.zeros(25, 25) and sy.simplify(P.trace()) == 9
    closed = sy.zeros(25, 25)
    for a1, a2, c1, c2 in itertools.product(range(5), repeat=4):
        if a1+a2 == c1+c2:
            closed[5*a1+a2, 5*c1+c2] = sy.sqrt(b[a1]*b[a2]*b[c1]*b[c2])/comb(8, a1+a2)
    assert sy.simplify(P - closed) == sy.zeros(25, 25), "closed form mismatch"
    # correctly rounded float table (mpmath 50 digits -> one rounding, rel err <= u)
    mpmath.mp.dps = 50
    T = np.zeros((5, 5, 5, 5))
    for a1, a2, c1, c2 in itertools.product(range(5), repeat=4):
        if a1+a2 == c1+c2:
            T[a1, a2, c1, c2] = float(mpmath.sqrt(mpmath.mpf(b[a1]*b[a2]*b[c1]*b[c2]))/comb(8, a1+a2))
    return T

# ---------- chain geometry ----------------------------------------------------------
def geometry(n, ring, weights=None):
    bonds = [(i, (i+1) % n) for i in range(n if ring else n-1)]
    w = weights if weights is not None else [1]*len(bonds)
    assert len(w) == len(bonds)
    return bonds, w

def sector(n):
    st = [c for c in itertools.product(range(5), repeat=n) if sum(c) == 2*n]
    return st, {c: i for i, c in enumerate(st)}

def build_H(n, ring, P4f, weights=None):
    bonds, w = geometry(n, ring, weights)
    st, idx = sector(n)
    R, C, V = [], [], []
    for j, c in enumerate(st):
        for (p, q), wb in zip(bonds, w):
            s = c[p] + c[q]
            for a1 in range(max(0, s-4), min(4, s)+1):
                c2 = list(c); c2[p], c2[q] = a1, s-a1
                R.append(idx[tuple(c2)]); C.append(j); V.append(wb*P4f[a1, s-a1, c[p], c[q]])
    H = sp.csr_matrix((V, (R, C)), shape=(len(st),)*2)
    H.sum_duplicates()
    return H, st, idx, bonds, w

# ---------- 2. exact kernel vectors -------------------------------------------------
def kernel_vectors(n, ring, st):
    bonds, _ = geometry(n, ring)
    deg = [0]*n
    for p, q in bonds: deg[p] += 1; deg[q] += 1
    caps = [4-d for d in deg]
    D = 2*n - len(bonds)
    P = np.zeros((5,)*n, dtype=np.int64); P[(0,)*n] = 1
    for p, q in bonds:                                # multiply by (z_p - z_q)
        P = np.roll(P, 1, axis=p) - np.roll(P, 1, axis=q)
    for i in range(n):                                # deg_{z_i} P == #bonds at i, so z^G never wraps
        assert not np.any(np.take(P, range(deg[i]+1, 5), axis=i)) and np.any(np.take(P, [deg[i]], axis=i))
    flat = np.ravel_multi_index(np.array(st).T, (5,)*n)
    rows, leads = [], set()
    for G in itertools.product(*[range(c+1) for c in caps]):
        if sum(G) != D: continue
        F = P
        for i, g in enumerate(G):
            assert g + deg[i] <= 4
            F = np.roll(F, g, axis=i)
        for p, q in bonds:                            # exact: sum_{a_p+a_q=s} F = 0 for all s, rest
            A = np.moveaxis(F, (p, q), (0, 1))
            for s in range(9):
                tot = sum(A[a, s-a] for a in range(max(0, s-4), min(4, s)+1))
                assert not np.any(tot), ("not in kernel", G, (p, q), s)
        row = F.ravel()[flat]
        assert np.abs(row).sum() == np.abs(F).sum()   # all support inside Sz = 0 sector
        leads.add(int(np.nonzero(row)[0][-1]))        # lex-leading position (st is lex ordered)
        rows.append(row)
    k = len(rows)
    assert len(leads) == k, "leading monomials not distinct"
    try:
        import flint
        p = 2**31 - 1
        M = flint.nmod_mat(k, len(st), [int(x) % p for r in rows for x in r], p)
        assert M.rank() == k
        rk = "rank mod p = %d" % k
    except ImportError:
        rk = "flint missing"
    return k, rk

# ---------- 3. symmetry blocks + certified inertia -----------------------------------
def sym_blocks(n, ring, st, idx):
    def F_(c): return tuple(4-a for a in c)
    def R_(c): return tuple(c[(-i) % n] for i in range(n)) if ring else tuple(reversed(c))
    out = {}
    for cF, cR in itertools.product((1, -1), repeat=2):
        cols, sizes, seen = [], [], set()
        for c in st:
            r = min(idx[c], idx[F_(c)], idx[R_(c)], idx[F_(R_(c))])
            if r in seen: continue
            seen.add(r); rc = st[r]
            sign, ok = {}, True
            for y, ch in ((rc, 1), (F_(rc), cF), (R_(rc), cR), (F_(R_(rc)), cF*cR)):
                iy = idx[y]
                if iy in sign and sign[iy] != ch: ok = False
                sign[iy] = ch
            if ok:
                cols.append(sign); sizes.append(len(sign))
        Rr, Cc, Vv = [], [], []
        for j, sg in enumerate(cols):
            for i, s in sg.items(): Rr.append(i); Cc.append(j); Vv.append(float(s))
        W = sp.csc_matrix((Vv, (Rr, Cc)), shape=(len(st), len(cols)))
        out[(cF, cR)] = (W, np.array(sizes, dtype=float))
    assert sum(W.shape[1] for W, _ in out.values()) == len(st)
    return out

def inertia_d(d):
    N = d.shape[0]; neg = zer = 0; i = 0
    while i < N:
        if i+1 < N and d[i+1, i] != 0:
            a, bb, c = Fr(d[i, i]), Fr(d[i+1, i]), Fr(d[i+1, i+1])
            assert Fr(d[i, i+1]) == bb
            det = a*c - bb*bb
            if det < 0: neg += 1
            elif det > 0: neg += 2 if a + c < 0 else 0
            else: zer += 1 + (a + c == 0); neg += (a + c < 0)
            i += 2
        else:
            neg += d[i, i] < 0; zer += d[i, i] == 0; i += 1
    return neg, zer

def certify_block(H, W, sizes, g, nb_terms):
    HW = H @ W
    A = (W.T @ HW).toarray()
    Wa = abs(W)
    T = (Wa.T @ (H @ Wa)).toarray()                    # |W|^T |H| |W| (H >= 0 entrywise)
    del HW
    A[np.diag_indices_from(A)] -= g*sizes              # g*|O| exact (|O| in {1,2,4})
    N = A.shape[0]
    errA = ((gam(40) + gam(nb_terms+3))*np.linalg.norm(T)*(1+gam(40)) + u*np.linalg.norm(A))*(1+1e-6)
    del T
    lu, d, perm = sla.ldl(A, lower=True, hermitian=True)
    Lt = lu[perm]
    assert np.allclose(Lt, np.tril(Lt), atol=0) and np.all(np.diag(Lt) == 1.0)
    neg, zer = inertia_d(d)
    Y = lu @ (d @ lu.T)
    res = np.linalg.norm(Y - A)/(1-u)
    del Y
    absd = np.abs(d)
    Z = np.abs(lu) @ (absd @ np.abs(lu).T)
    e = (res + gam(2*N+2)*np.linalg.norm(Z)/(1-gam(2*N)) + errA)*(1+1e-6)
    return neg, zer, e, N

def float_gap(H, W, sizes, k):
    """non-rigorous: eigenvalues of U^T H U, U = W diag(sizes)^-1/2 (cross-check only)"""
    s = 1/np.sqrt(sizes)
    B = (W.T @ (H @ W)).toarray()*np.outer(s, s)
    ev = sla.eigh(B, eigvals_only=True, driver="evr")
    return ev[k] if k < len(ev) else np.inf, ev

def run(label, n, ring, P4f, weights=None, g=None):
    t0 = time.time()
    H, st, idx, bonds, w = build_H(n, ring, P4f, weights)
    k, rk = kernel_vectors(n, ring, st)
    blocks = sym_blocks(n, ring, st, idx)
    nb_terms = len(bonds)
    # float scan per block: number of ~zero eigenvalues and first nonzero one
    fl = {}
    for key, (W, sizes) in blocks.items():
        _, ev = float_gap(H, W, sizes, 0)
        kz = int(np.sum(ev < 1e-8)); fl[key] = (kz, ev[kz] if kz < len(ev) else np.inf)
    eps_float = min(v[1] for v in fl.values())
    assert sum(v[0] for v in fl.values()) == k
    if g is None:
        g = float(np.floor((eps_float - 2e-10)*1e10)/1e10)
    tot_neg, emax, rows = 0, 0.0, []
    for key, (W, sizes) in blocks.items():
        neg, zer, e, N = certify_block(H, W, sizes, g, nb_terms)
        assert zer == 0
        tot_neg += neg; emax = max(emax, e)
        rows.append("    block F%+d R%+d: dim %4d  #neg(d)=%4d  float kernel=%4d  float first nonzero=%.12f  e=%.2e"
                    % (key[0], key[1], N, neg, fl[key][0], fl[key][1], e))
    ok = (tot_neg == k) and (Fr(g) - Fr(emax) > 0)
    lower = Fr(g) - Fr(emax)
    lo9 = Fr(int(lower*10**9), 10**9)                   # round down
    print("%s: n=%d ring=%s weights=%s dimSz0=%d  exact kernel>=%d (%s)  eps_float=%.12f" %
          (label, n, ring, w if weights else "1", len(st), k, rk, eps_float))
    print("\n".join(rows))
    print("    g=%r  sum #neg=%d  -> %s: smallest nonzero eigenvalue >= g - e_max >= %s = %.9f  [%.1fs]" %
          (g, tot_neg, "CERTIFIED" if ok else "FAIL", lo9, float(lo9), time.time()-t0), flush=True)
    assert ok
    return lo9, eps_float

if __name__ == "__main__":
    P4f = exact_P4()
    print("P4: exact SymPy X(X+3)(X+5)(X+6)/2520 == closed form sqrt(b b b b)/C(8,s): OK; projector, trace 9: OK", flush=True)
    which = sys.argv[1:] or ["open", "ring", "w482"]
    res = {}
    if "open" in which:
        for n in range(3, 8): res[("open", n)] = run("open", n, False, P4f)
    if "ring" in which:
        for m in range(3, 8): res[("ring", m)] = run("ring", m, True, P4f)
    if "w482" in which:
        res["w482"] = run("weighted7 (#482)", 7, False, P4f, weights=[10, 14, 16, 16, 14, 10])
    print("RESULTS", {str(k_): (str(v[0]), float(v[1])) for k_, v in res.items()})
