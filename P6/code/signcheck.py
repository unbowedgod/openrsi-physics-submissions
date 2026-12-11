"""For every code in a database file, check that the Choi stabilizer group is well defined and obeys Rall's rule:
  1. the N binary generators (rows and w*rows) are independent over GF(2), so the group has 2^N distinct Paulis;
  2. the generators pairwise commute;
  3. with weight-rule signs on the GENERATORS only, every one of the 2^N elements produced by exact Pauli
     multiplication has sign (-1)^{wt/2} (wt even), as Rall's rule requires (so -I is not generated).
usage: signcheck.py <file.magma> [nslices slice]"""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from m3scan import load_magma
from replay_r3 import gens_with_phases
from stab import group_arrays


def gf2_rank(vecs):
    basis = {}
    for v in vecs:
        while v:
            h = v.bit_length() - 1
            if h not in basis:
                basis[h] = v
                break
            v ^= basis[h]
    return len(basis)


path = sys.argv[1]
ns, sl = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (1, 0)
codes = load_magma(path)
t0 = time.time(); bad = []; total = 0; done = 0
for ci, (N, rows) in enumerate(codes):
    if ci % ns != sl:
        continue
    gens = gens_with_phases(rows, N)
    assert len(gens) == N
    ok = gf2_rank([x | (z << N) for (_, x, z) in gens]) == N
    for a in range(N):
        for b in range(a + 1, N):
            _, xa, za = gens[a]; _, xb, zb = gens[b]
            ok &= (bin(xa & zb).count('1') + bin(za & xb).count('1')) % 2 == 0
    k, x, z = group_arrays(gens)
    e = (k - np.bitwise_count(x & z).astype(np.int64)) % 4      # phase of the Hermitian form: 0 -> +, 2 -> -
    w = np.bitwise_count(x | z).astype(np.int64)
    ok &= bool(np.all(((e == 0) & (w % 4 == 0)) | ((e == 2) & (w % 4 == 2))))
    if not ok:
        bad.append(ci)
    total += len(x); done += 1
print(os.path.basename(path), 'slice %d/%d' % (sl, ns), 'codes', done, 'elements checked', total,
      'codes violating', len(bad), bad[:10], '%.0fs' % (time.time() - t0), flush=True)
