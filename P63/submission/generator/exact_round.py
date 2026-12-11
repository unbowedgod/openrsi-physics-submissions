"""Round the SDP Gram blocks to multiples of 1/den, verify exactly: (1) each block is PSD (rational LDL^T with
semidefinite pivoting), (2) the full residual Delta - fixed squares - free Gram forms has all coefficients >= 0."""
import pickle, sys, numpy as np
from fractions import Fraction as Fr
from collections import defaultdict
from layers import delta_and_P
def psd_exact(M):
    """M: list of lists of Fractions, symmetric. Returns True iff PSD (exact)."""
    n = len(M); A = [row[:] for row in M]; active = list(range(n))
    while active:
        # pick a positive pivot on the diagonal
        piv = next((i for i in active if A[i][i] > 0), None)
        if piv is None:
            # all remaining diagonals <= 0: PSD iff they and the whole remaining block are zero
            return all(A[i][j] == 0 for i in active for j in active)
        if any(A[i][i] < 0 for i in active): return False
        p = A[piv][piv]; active.remove(piv)
        for i in active:
            if A[i][piv] == 0: continue
            f = A[i][piv] / p
            for j in active: A[i][j] -= f * A[piv][j]
    return True
g = sys.argv[1]; den = int(sys.argv[2]) if len(sys.argv) > 2 else 4
free, info, fixed, sol = pickle.load(open(f'out/{g}.sdp.pkl', 'rb'))
k, Dl, P = delta_and_P('g/' + g)
R = defaultdict(Fr)
for u, v in Dl.items(): R[u] += v
for u, v in fixed.items(): R[u] -= v
allpsd = True; exactG = {}
for sm in free:
    sh, bl, A = info[sm]; G = sol[sm]; n = len(bl)
    M = [[Fr(round(G[i, j] * den), den) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i): M[i][j] = M[j][i]
    ok = psd_exact(M); allpsd &= ok
    exactG[sm] = M
    for i in range(n):
        for j in range(i, n):
            R[sh + bl[i] + bl[j]] -= M[i][j] * (1 if i == j else 2)
neg = [(u, v) for u, v in R.items() if v < 0]
print('all blocks PSD (exact):', allpsd, '| residual negative coefficients:', len(neg), '| min', min(R.values()),
      '| positive residual terms', sum(1 for v in R.values() if v > 0))
pickle.dump((free, info, exactG, {u: v for u, v in R.items() if v}), open(f'out/{g}.exact.pkl', 'wb'))
