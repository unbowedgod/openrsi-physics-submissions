"""V6 (evidence only, not used in any proof): minors of order 1-3 of <p_a, K p_b> for path kernels of length 3-4 at odd N."""
import mpmath as mp
from v2_tn import Mmat, min_minor
from tp2mp import path_kernel_fn
mp.mp.dps = 60
for N in (5, 7):
    for Js in ([1, 3, 1], [6, 0.5, 6], [4, 4, 4], [2, 7, 2, 7]):
        K = path_kernel_fn(N, Js, Lmax=100)
        Mx = Mmat(N, K)
        print(N, Js, "min scaled minors order 1,2,3:", [mp.nstr(min_minor(Mx, o)[0], 4) for o in (1, 2, 3)], flush=True)
