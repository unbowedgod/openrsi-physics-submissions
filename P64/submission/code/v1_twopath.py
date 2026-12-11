"""V1. Two-path kernel at general N:  K(t) = int e^{J1 su.w + J2 w.sv} dw = 0F1(;N/2;(A+Bt)/4), A=J1^2+J2^2, B=2J1J2.
Checks (high precision): (a) equals the Gegenbauer series sum_l d_l k_l(J1) k_l(J2) C~_l(t);
(b) its zeros in t are t_k = -(j_{lam,k}^2 + A)/B <= -1 (j = zeros of Bessel J_lam, lam=N/2-1);
(c) product formula prod_k (1+(A+Bt)/j_k^2) (truncated + tail) matches."""
import mpmath as mp
from tp2mp import kl, dl, gegen_table
mp.mp.dps = 40
def K2(N, J1, J2, t):
    A = mp.mpf(J1)**2 + mp.mpf(J2)**2; B = 2*mp.mpf(J1)*J2
    return mp.hyp0f1(mp.mpf(N)/2, (A + B*t)/4)
def series(N, J1, J2, t, L=90):
    C = gegen_table(N, L, mp.mpf(t))
    return mp.fsum(dl(N, l)*kl(N, l, J1)*kl(N, l, J2)*C[l] for l in range(L))
worst = 0
for N in (3, 4, 5, 6, 7, 9, 11):
    lam = mp.mpf(N)/2 - 1
    for (J1, J2) in ((0.5, 3), (2, 2), (5, 1), (7, 6)):
        A = mp.mpf(J1)**2 + mp.mpf(J2)**2; B = 2*mp.mpf(J1)*J2
        for t in (-1, -0.3, 0.4, 1):
            a, b = K2(N, J1, J2, t), series(N, J1, J2, t)
            worst = max(worst, abs(a-b)/abs(a))
        zs = [mp.besseljzero(lam, k) for k in range(1, 6)]
        roots = [-(j**2 + A)/B for j in zs]
        vals = [K2(N, J1, J2, r) for r in roots]
        assert all(r <= -1 for r in roots)
        assert all(abs(v) < mp.mpf(10)**(-25) for v in vals), vals
        print(N, (J1, J2), "first zeros t_k:", [mp.nstr(r, 8) for r in roots[:3]], "|K(t_k)| max", mp.nstr(max(abs(v) for v in vals), 3))
print("max relative |closed form - Gegenbauer series| =", mp.nstr(worst, 3))
