"""P21 core: 12x12 open triangular Heisenberg (Pauli units), Clifford-conjugated MPO, FP64 MPS tools.

Independent implementation (own lattice, own Clifford conjugation, own MPO automaton).
Convention: psi = C |mps>, C = G_n ... G_1 (gates applied in file order), so E = <mps| C^dag H C |mps>.
MPS tensors A[k] shape (Dl, 2, Dr), real float64; order[k] = lattice site at MPS position k.
"""
import itertools, os, time
import numpy as np

L = 12
N = L * L


def lattice_bonds():
    b = []
    for x in range(L):
        for y in range(L):
            s = x * L + y
            if y + 1 < L: b.append((s, s + 1))
            if x + 1 < L: b.append((s, s + L))
            if x + 1 < L and y + 1 < L: b.append((s, s + L + 1))
    assert len(b) == 385
    return b


P = {"I": np.eye(2, dtype=complex), "X": np.array([[0, 1], [1, 0]], complex),
     "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1.0 + 0j, -1.0])}
G1 = {"H": np.array([[1, 1], [1, -1]], complex) / np.sqrt(2), "S": np.diag([1, 1j]),
      "S_DAG": np.diag([1, -1j]), "X": P["X"], "Y": P["Y"], "Z": P["Z"]}
G2 = {"CX": np.eye(4, dtype=complex)[[0, 1, 3, 2]], "CZ": np.diag([1, 1, 1, -1]).astype(complex),
      "SWAP": np.eye(4, dtype=complex)[[0, 2, 1, 3]]}
G2["CNOT"] = G2["CX"]


def _ident(m, nq):
    for lets in itertools.product("IXYZ", repeat=nq):
        p = P[lets[0]] if nq == 1 else np.kron(P[lets[0]], P[lets[1]])
        t = np.trace(p.conj().T @ m) / 2 ** nq
        if abs(abs(t) - 1) < 1e-9:
            assert abs(t.imag) < 1e-9
            return int(round(t.real)), "".join(lets)
    raise ValueError("not Clifford")


def conj_table():
    T = {}
    for g, m in G1.items():
        T[g] = {a: _ident(m.conj().T @ P[a] @ m, 1) for a in "IXYZ"}
    for g, m in G2.items():
        T[g] = {a + b: _ident(m.conj().T @ np.kron(P[a], P[b]) @ m, 2) for a in "IXYZ" for b in "IXYZ"}
    return T


def read_gates(path):
    gates = []
    if path and os.path.exists(path):
        for ln in open(path):
            t = ln.split()
            if t and not t[0].startswith("#"):
                gates.append((t[0].upper(), tuple(int(v) for v in t[1:])))
    return gates


def hamiltonian_strings(gates=(), bonds=None):
    """Pauli strings of C^dag H C as {frozen ((site, op),...): coef}."""
    bonds = bonds or lattice_bonds()
    T = conj_table()
    acc = {}
    for i, j in bonds:
        for a in "XYZ":
            p = {i: a, j: a}; c = 1
            for g, qs in reversed(list(gates)):   # C^dag P C: innermost is last gate
                if len(qs) == 1:
                    s, b = T[g][p.get(qs[0], "I")]; c *= s; p[qs[0]] = b
                else:
                    s, b = T[g][p.get(qs[0], "I") + p.get(qs[1], "I")]; c *= s
                    p[qs[0]], p[qs[1]] = b[0], b[1]
            key = tuple(sorted((q, o) for q, o in p.items() if o != "I"))
            acc[key] = acc.get(key, 0) + c
    return {k: v for k, v in acc.items() if v != 0}


# real operators: Y = i*y, y = [[0,-1],[1,0]]
R = {"I": np.eye(2), "X": np.array([[0., 1], [1, 0]]), "y": np.array([[0., -1], [1, 0]]), "Z": np.diag([1., -1])}


def build_mpo(strings, order):
    """Real MPO list W[k] (wl, 2, 2, wr) [in, s_out(bra), s_in(ket), out]. state0=not started, state1=done."""
    pos = {s: k for k, s in enumerate(order)}
    terms = []
    for key, c in strings.items():
        ops = sorted((pos[s], o) for s, o in key)
        ny = sum(o == "Y" for _, o in ops)
        if ny % 2: continue                                # zero on real states
        terms.append((c * (-1) ** (ny // 2), [(k, "y" if o == "Y" else o) for k, o in ops]))
    chans = [dict() for _ in range(N + 1)]
    trans = [dict() for _ in range(N)]
    for c, ops in terms:
        at = dict(ops); first, last = ops[0][0], ops[-1][0]
        cin, pre = 0, ()
        for k in range(first, last + 1):
            o = at.get(k, "I")
            if k == last:
                trans[k][(cin, 1, o)] = trans[k].get((cin, 1, o), 0) + c; break
            pre += ((k, o),)
            if pre not in chans[k + 1]: chans[k + 1][pre] = len(chans[k + 1]) + 2
            cout = chans[k + 1][pre]; trans[k][(cin, cout, o)] = 1.0; cin = cout
    w = [len(ch) + 2 for ch in chans]
    W = []
    for k in range(N):
        t = np.zeros((w[k], 2, 2, w[k + 1]))
        t[0, :, :, 0] = R["I"]; t[1, :, :, 1] = R["I"]
        for (a, b, o), c in trans[k].items(): t[a, :, :, b] += c * R[o]
        if k == 0: t = t[:1]
        if k == N - 1: t = t[:, :, :, 1:2]
        W.append(t)
    return W, max(w), len(terms)


def load_mps(path):
    z = np.load(path)
    order = [int(v) for v in z["order"]]
    A = [np.ascontiguousarray(z[f"A{k}"], dtype=np.float64) for k in range(N)]
    return order, A


def save_mps(path, order, A):
    tmp = path + ".tmp.npz"
    np.savez(tmp, order=np.array(order, dtype=np.int64), **{f"A{k}": A[k] for k in range(N)})
    os.replace(tmp, path)


def left_env_step(Lenv, A, W):
    # Lenv[a_bra, w, a_ket]; A ket (a,s,b); W[w, sb, sk, w']
    t = np.tensordot(Lenv, A, (2, 0))                  # (a_bra, w, s_k, b_k)
    t = np.tensordot(t, W, ((1, 2), (0, 2)))            # (a_bra, b_k, s_b, w')
    t = np.tensordot(A, t, ((0, 1), (0, 2)))            # (b_bra, b_k, w')
    return np.ascontiguousarray(t.transpose(0, 2, 1))   # (b_bra, w', b_k)


def right_env_step(Renv, A, W):
    # Renv[b_bra, w', b_ket]
    t = np.tensordot(A, Renv, (2, 2))                   # (a_k, s_k, b_bra, w')
    t = np.tensordot(t, W, ((1, 3), (2, 3)))             # (a_k, b_bra, w, s_b)
    t = np.tensordot(A, t, ((1, 2), (3, 1)))             # (a_bra, a_k, w)
    return np.ascontiguousarray(t.transpose(0, 2, 1))   # (a_bra, w, a_k)


def energy(A, W, verbose=False):
    Lenv = np.ones((1, 1, 1)); nrm = np.ones((1, 1))
    t0 = time.time()
    for k in range(N):
        Lenv = left_env_step(Lenv, A[k], W[k])
        nrm = np.tensordot(np.tensordot(nrm, A[k], (1, 0)), A[k], ((0, 1), (0, 1)))
        if verbose and k % 24 == 0: print(f"  site {k} {time.time()-t0:.0f}s", flush=True)
    return float(Lenv[0, 0, 0] / nrm[0, 0]), float(nrm[0, 0])


def bond_dims(A):
    return [A[0].shape[0]] + [a.shape[2] for a in A]
