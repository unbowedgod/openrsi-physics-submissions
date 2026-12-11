"""Heralded dual-rail GHZ/Bell yield of a linear-optical circuit (numeric, permanents).
Model: m modes, single photons in modes `inp`, unitary U (out = U in), output modes `outm`
(n dual-rail pairs), the rest detected with PNR. Success for a herald pattern iff the
conditional output state lies in the one-photon-per-pair subspace of some pairing and is
LU-equivalent to GHZ_n (n=2: Bell, i.e. maximally entangled)."""
import itertools, math, numpy as np

def perm(M):
    n = M.shape[0]
    if n == 0: return 1.0
    tot = 0j
    for s in range(1, 1 << n):
        cols = [j for j in range(n) if s >> j & 1]
        tot += (-1) ** len(cols) * np.prod(M[:, cols].sum(1))
    return (-1) ** n * tot

def patterns(modes, k):
    for c in itertools.combinations_with_replacement(modes, k):
        yield c  # multiset of mode indices

def amp(U, inp, outmulti):
    # <out| U |in> for single photons in inp; out given as sorted multiset
    rows = list(outmulti)
    M = U[np.ix_(rows, inp)]
    norm = math.prod(math.factorial(outmulti.count(r)) for r in set(outmulti))
    return perm(M) / math.sqrt(norm)

def pairings(modes):
    if not modes: yield []; return
    a = modes[0]
    for i in range(1, len(modes)):
        b = modes[i]; rest = modes[1:i] + modes[i + 1:]
        for p in pairings(rest): yield [(a, b)] + p

def ghz_score(psi, n):
    """psi: 2^n tensor (normalized). Return True iff LU-equivalent to GHZ_n.
    Test: every single-qubit reduced state is I/2 and Schmidt rank 2 across every bipartition
    with equal coefficients... For n=2: maximally entangled. For n=3: 3-tangle = 1."""
    psi = psi.reshape([2] * n)
    if n == 2:
        s = np.linalg.svd(psi, compute_uv=False)
        return np.allclose(s, [1 / math.sqrt(2)] * 2, atol=1e-9)
    if n == 3:
        a = psi
        d1 = (a[0,0,0]**2*a[1,1,1]**2 + a[0,0,1]**2*a[1,1,0]**2 + a[0,1,0]**2*a[1,0,1]**2 + a[1,0,0]**2*a[0,1,1]**2)
        d2 = (a[0,0,0]*a[1,1,1]*a[0,1,1]*a[1,0,0] + a[0,0,0]*a[1,1,1]*a[1,0,1]*a[0,1,0]
              + a[0,0,0]*a[1,1,1]*a[1,1,0]*a[0,0,1] + a[0,1,1]*a[1,0,0]*a[1,0,1]*a[0,1,0]
              + a[0,1,1]*a[1,0,0]*a[1,1,0]*a[0,0,1] + a[1,0,1]*a[0,1,0]*a[1,1,0]*a[0,0,1])
        d3 = a[0,0,0]*a[1,1,0]*a[1,0,1]*a[0,1,1] + a[1,1,1]*a[0,0,1]*a[0,1,0]*a[1,0,0]
        tau = 4 * abs(d1 - 2 * d2 + 4 * d3)
        return abs(tau - 1) < 1e-9
    raise NotImplementedError

def analyse(U, inp, outm, n, repair=False, tol=1e-12):
    m = U.shape[0]; N = len(inp)
    her = [k for k in range(m) if k not in outm]
    outstates = list(patterns(outm, n))
    allpairs = list(pairings(list(outm)))
    res = {}  # pairing index -> total prob ; plus 'repair'
    tot_fixed = np.zeros(len(allpairs)); tot_rep = 0.0; hits = []
    for h in patterns(her, N - n):
        vec = {o: amp(U, inp, tuple(sorted(h + o))) for o in outstates}
        p = sum(abs(v) ** 2 for v in vec.values())
        if p < tol: continue
        ok_any = False
        for pi, P in enumerate(allpairs):
            inside = 0.0; psi = np.zeros(2 ** n, complex)
            for bits in itertools.product([0, 1], repeat=n):
                o = tuple(sorted(P[q][bits[q]] for q in range(n)))
                psi[int(''.join(map(str, bits)), 2)] = vec[o]
            if abs(np.vdot(psi, psi).real - p) > 1e-10 * max(1, p): continue
            if ghz_score(psi / math.sqrt(p), n):
                tot_fixed[pi] += p; ok_any = True
        if ok_any: tot_rep += p; hits.append((h, p))
    return tot_fixed, allpairs, tot_rep, hits

def bs(m, i, j, t=1/math.sqrt(2)):
    U = np.eye(m, dtype=complex); r = math.sqrt(1 - t * t)
    U[i, i] = t; U[i, j] = r; U[j, i] = r; U[j, j] = -t
    return U

def embed(m, modes, V):
    U = np.eye(m, dtype=complex); U[np.ix_(modes, modes)] = V; return U
