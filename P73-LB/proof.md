# Cumulative-exposure split certificate for the bit-flipped CCZ exposure floor

## Model (as in Problem 73 and issue #288)
Time is measured in units of 1/Omega_max. A measurable shared drive u(t) with |u| <= 1 acts on the three
symmetric sectors k = 1, 2, 3 (Hamming weight k, perfect blockade):

    i d/dt (g_k, r_k) = (sqrt(k)/2) [[0, u], [conj(u), 0]] (g_k, r_k),   (g_k, r_k)(0) = (1, 0).

With X_k = i r_k this reads dX_k/dt = sqrt(k) u g_k / 2, dg_k/dt = -sqrt(k) conj(u) X_k / 2 (the coordinates of
#288). Exposure averaged over the 8 computational inputs: h(T) = int_0^T c dt, c = (3|X1|^2 + 3|X2|^2 + |X3|^2)/8.
An exact bit-flipped CCZ ends with X_k(T) = 0 and (g_1, g_2, g_3)(T) = (z, -z^2, z^3), |z| = 1.

## Theorem
For every exact bit-flipped CCZ in this model, h(T) >= B with B = 18/5, using the certificate in submission/certificate.json.gz with U = 18/5 and 12 cells.

## Certificate structure
Following the cumulative-exposure partition of Zhao et al. (arXiv:2611.07388v2, Sec. III.3), we cut the
exposure range [0, U] at rational knots 0 = e_0 < ... < e_J = U and on cell j use a polynomial
V_j(xi, x), xi = (h - e_{j-1}) / W_j in [0, 1], W_j = e_j - e_{j-1}. The certificate gives, exactly over Q(sqrt2, sqrt3):

  (D_j) c - L_u V_j - (c / W_j) dV_j/dxi = v* Q0_j v + xi(1 - xi) w* Q1_j w   (mod |g_k|^2+|X_k|^2 = 1, |u|^2 = 1),
        Q0_j, Q1_j positive definite;
  (C_j) V_j(1, x) = V_{j+1}(0, x);
  (T_j) V_j(xi, e) + n = a* T0_j a + xi(1 - xi) b* T1_j b, with e = (g = (1,-1,1), X = 0), T0_j, T1_j PD;
  (I)   each V_j is real and invariant under (g_k, X_k) -> e^{i k alpha}(g_k, X_k).

## Proof
Let a trajectory realise the gate with total exposure H. If H >= U, then H >= B because B <= U. Otherwise
define V(t) = V_j(xi(t), x(t)) while h(t) lies in cell j. Along the trajectory d/dt V_j = L_u V_j + (c/W_j) dV_j/dxi
(chain rule, absolutely continuous). The left side of (D_j) is affine in u, so its non-negativity for |u| = 1
(given by the identity, since xi(1-xi) >= 0 on the cell) extends to |u| <= 1; hence dV/dt <= c. By (C_j), V is
continuous across knots. Integrating, H = h(T) >= V(T) - V(0). By (I), V_j(xi, x(T)) = V_j(xi, e) because the end
point is a qubit-phase rotation of e and X(T) = 0; by (T_j) this is >= -n. With V(0) = V_1(0, x0),
x0 = (g = (1,1,1), X = 0), we get H >= -n - V_1(0, x0) >= B. QED.
