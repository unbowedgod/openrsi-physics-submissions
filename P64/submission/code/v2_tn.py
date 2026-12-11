"""V2. Consistency check of the TN step: M_ab = <p_a, K_R p_b> (p_a = sqrt(d_a) C~_a orthonormal in L^2(mu_N)),
K_R = product of kernels of a bundle of single edges and 2-paths. All minors of order 1..3 of the 8x8 corner must be >= 0.
High-precision Gauss quadrature (exact for polynomials of degree < 2Q; K_R entire, error far below printed scale)."""
import mpmath as mp, itertools, sys
from tp2mp import gegen_table, dl, gl_nodes
mp.mp.dps = 60
def nodes(N, Q):
    if N % 2 == 1:
        return [(t, w*(1-t*t)**((N-3)//2)) for t, w in gl_nodes(Q)]
    return [(mp.cos(mp.pi*(k+mp.mpf(1)/2)/Q), (1-mp.cos(mp.pi*(k+mp.mpf(1)/2)/Q)**2)**(mp.mpf(N-2)/2)) for k in range(Q)]
def Mmat(N, K, M=8, Q=90):
    nd = nodes(N, Q); Z = mp.fsum(w for _, w in nd)
    A = [[mp.mpf(0)]*M for _ in range(M)]
    for t, w in nd:
        C = gegen_table(N, M, t); kv = K(t)
        for a in range(M):
            for b in range(a, M):
                A[a][b] += w*kv*C[a]*C[b]
    for a in range(M):
        for b in range(a):
            A[a][b] = A[b][a]
    return [[A[a][b]/Z*mp.sqrt(dl(N, a)*dl(N, b)) for b in range(M)] for a in range(M)]
def edge(J): return lambda t: mp.e**(mp.mpf(J)*t)
def two(N, J1, J2):
    A = mp.mpf(J1)**2+mp.mpf(J2)**2; B = 2*mp.mpf(J1)*J2
    return lambda t: mp.hyp0f1(mp.mpf(N)/2, (A+B*t)/4)
def min_minor(Mx, order):
    n = len(Mx); best = (mp.inf, None)
    for rows in itertools.combinations(range(n), order):
        for cols in itertools.combinations(range(n), order):
            d = mp.det(mp.matrix([[Mx[r][c] for c in cols] for r in rows]))
            scale = mp.fprod(max(abs(Mx[r][c]) for c in cols) for r in rows)
            if d/scale < best[0]: best = (d/scale, (rows, cols))
    return best
if __name__ == "__main__":
  bundles = {
   "edge J=3": lambda N: [edge(3)],
   "2-path (1,6)": lambda N: [two(N, 1, 6)],
   "2-path (4,4)+2-path (2,7)": lambda N: [two(N, 4, 4), two(N, 2, 7)],
   "edge 2 + 2-path (3,5) + 2-path (6,6)": lambda N: [edge(2), two(N, 3, 5), two(N, 6, 6)],
  }
  for N in (3, 5, 7):
      for name, mk in bundles.items():
          ks = mk(N)
          Mx = Mmat(N, lambda t: mp.fprod(k(t) for k in ks))
          out = [min_minor(Mx, o)[0] for o in (1, 2, 3)]
          print(N, name, "min scaled minor of order 1,2,3:", [mp.nstr(x, 4) for x in out], flush=True)
          assert all(x > -mp.mpf(10)**-30 for x in out)
