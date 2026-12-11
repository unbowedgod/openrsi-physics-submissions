"""Sanity: reproduce the proved (12,6) case numerically (floats): Q_{12,6}(L) = (zeta_L(12)-zeta_A(12))/(zeta_L(6)-zeta_A(6)) > 12/6
on the fundamental domain (Bétermin arXiv:2104.09795 Thm 1.1), and the monotonicity mechanism g(s)=(zeta_L(s)-zeta_A(s))/s."""
import numpy as np
N = 60
m, n = np.meshgrid(np.arange(-N, N + 1), np.arange(-N, N + 1)); k = ~((m == 0) & (n == 0)); m = m[k].astype(float); n = n[k].astype(float)
def Z(x, y, s):
    q = ((m * x + n) ** 2 + (m * y) ** 2) / y
    return np.sum(q ** (-s / 2))
rx, ry = 0.5, np.sqrt(3) / 2
best = (9e9, None)
for x in np.linspace(0, 0.5, 51):
    for y in np.linspace(np.sqrt(1 - x * x), 3.0, 120):
        if abs(x - rx) < 1e-9 and abs(y - ry) < 1e-9: continue
        a = Z(x, y, 12) - Z(rx, ry, 12); b = Z(x, y, 6) - Z(rx, ry, 6)
        if b <= 0: continue
        Q = a / b
        if Q < best[0]: best = (Q, (round(x, 4), round(y, 4)))
print('min Q_{12,6} on grid (excluding rho) =', best, ' > 2:', best[0] > 2)
# near rho limit: ratio of Laplacians ~ (12*11/... ) just report Q at small offset
for h in [1e-2, 1e-3]:
    x, y = rx - h, ry + h
    print('Q near rho (h=%g):' % h, (Z(x, y, 12) - Z(rx, ry, 12)) / (Z(x, y, 6) - Z(rx, ry, 6)))
