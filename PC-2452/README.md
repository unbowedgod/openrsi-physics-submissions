# PC-2452: fixed points of the mass-preserving map T beyond −1 < k < 1/2

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/601

**Claim: partial result.** Two families of fixed points of the mass-renormalized iteration T, outside
the class proven in arXiv:2412.01544 (Thm 5.2: spherical isotropic polytropes, −1 < k < 1/2):

* **Theorem A (spherical, computer-assisted).** In the exact setting of arXiv:2412.01544
  (M = 1, R = 1, E0 = −1, Φ(E) = (E0 − E)_+^k, the set D of that paper), T has a fixed point in D
  for **every k in [−1/2, 3.47]** (polytropic index n = k + 3/2 in [1, 4.97]), and also for
  k = 3.48 and k = 3.49. This includes every k in [1/2, 3.47], which is new relative to Thm 5.2.
  The fixed point is explicit: a Lane–Emden polytrope rescaled to radius 1 and mass 1. Its
  first zero ξ1 and boundary mass m1 are enclosed with interval arithmetic.
* **Theorem B (flat axisymmetric disk, exact).** For the planar problem (surface density,
  three-dimensional Newtonian kernel, velocity integral over R², L = L_z), take any M > 0 and E0 < 0
  and the ansatz Φ(E, L_z) = (E0 − E)_+^(−1/2) (1 + g(L_z)) with g odd, measurable and |g| ≤ 1. Then
  T has the fixed point Σ*(r) = σ0 (1 − r²/R²)^(1/2) for r < R (and 0 outside), where
  R = 3πM/(8|E0|) and σ0 = 32E0²/(3π³M). It lies in the continuous, compactly supported radial
  densities. With g = 0 this is the isotropic Kalnajs (Maclaurin) disk. With g = sign(L_z) the disk
  is fully co-rotating, has net angular momentum and depends on L_z.

**What is not done.** The Lean milestone of this problem (the disk of arXiv:1406.7163, Fig. 1:
Φ = A (E0 − E)_+^0 (1 − 2|L_z|)_+, M = 0.3, E0 = −0.1) is not proved here. The relativistic cases are
not touched either. The Lean checker could not be run: the task package on Hugging Face is gated, and
there was no token on this machine.

**Honest context.** Neither family is a new *steady state*. Polytropes with 0 < n < 5 and the
Kalnajs disk are classical; arXiv:1406.7163, Remark (a) in Sect. 4, names the Kalnajs ansatz and
says it is increasing in E, which indicates instability. What is added here:

1. These steady states are fixed points of the exact map T studied in arXiv:2412.01544 and
   arXiv:1406.7163, with T's normalization.
2. A self-contained proof for the spherical range, made by a certified computation instead of the
   Darbo argument that stops at k < 1/2.
3. An exact flat-disk fixed point, including L_z-dependent rotating versions, for the
   flat-disk clause of the problem.

**Prior work on Theorem A.** Prior work. That the regular Lane-Emden solution has a finite first zero for 0 <= n < 5 is a classical result (standard in stellar-structure texts; we did not open a source for it, so we do not rely on it). Combined with Lemma 1 it would give (A) analytically for every k in (-1, 7/2). Our certified computation is an independent, self-contained proof with explicit enclosures of the first zero and boundary mass, and we claim only the computed range.

## Theorem A: proof

Write n = k + 3/2 and ψ = −1 − U. A fixed point means ρ = a ψ_+^n with Δψ = −4πρ on the unit ball B.

**Lemma 1 (reduction).** Let θ be the regular Lane–Emden solution, θ'' + (2/ξ)θ' + θ^n = 0 with
θ(0) = 1 and θ'(0) = 0. Suppose it has a first zero ξ1 < ∞, and let m1 = ξ1²|θ'(ξ1)| = ∫_0^ξ1 t²θ^n dt.
Put λ = ξ1/m1, a = ξ1²/(4πλ^(n−1)) and ρ*(r) = a λ^n θ(ξ1 r)^n on B (0 outside). Then ρ* ∈ D and
T(ρ*) = ρ*. The corresponding steady state is f* = (a/c_k)(−1 − E)_+^k.

*Proof.*
- **Potential.** Put ψ(r) = λθ(ξ1 r). Then Δψ = −λξ1²θ^n = −4πaλ^nθ^n = −4πρ* on B. Also ψ(1) = 0 and
  ψ'(1) = λξ1θ'(ξ1) = −λm1/ξ1 = −1. Let V = −1 − ψ on B and V = −1/r outside. V is C¹ across r = 1,
  because V(1) = −1 and V'(1) = 1 on both sides. So ΔV = 4πρ* on R³ and V → 0 at infinity. The
  difference V − U_ρ* is then harmonic and bounded on R³ and tends to 0, so V = U_ρ* by Liouville's
  theorem.
- **Mass.** ∫ρ* = 4πaλ^n m1/ξ1³ = λm1/ξ1 = 1.
- **Fixed point.** −1 − U_ρ* equals ψ ≥ 0 on B and 1/r − 1 < 0 outside. Hence
  ρ~ = c_k(−1 − U_ρ*)_+^n = (c_k/a)ρ*, A(ρ~) = a/c_k, and T(ρ*) = ρ*.
- **ρ* ∈ D.** ρ* ≥ 0 is radial and continuous, hence bounded and in L^p(B) for every p. It is
  decreasing because ξ²θ'(ξ) = −∫_0^ξ t²θ^n < 0.

T(ρ*) is well defined even for k ≥ 3/2, where the paper's uniform bound on A fails on D. ∎

**Lemma 2 (start, ξ0 = 2^−10).** On [0, ξ0] the regular solution exists, is unique and satisfies
the following bounds, with e = ξ0²/6:

- 1 − e ≤ θ(ξ0) ≤ 1 − e(1 − e)^n,
- −ξ0/3 ≤ θ'(ξ0) ≤ −(ξ0/3)(1 − e)^n.

*Proof.* θ = 1 − Kθ^n with (Kg)(ξ) = ∫_0^ξ s^−2 ∫_0^s t² g dt ds. K maps the set
{1 − ξ0²/6 ≤ g ≤ 1} into itself, with K1 = ξ²/6. It is a contraction there, because
n ξ0²/6 < 1. The bounds follow from (1 − e)^n ≤ θ^n ≤ 1. ∎

**Lemma 3 (end game).** At a point ξa, suppose θ(ξa) ∈ [t−, t+] with 0 < t− and t+ < 1, and
m(ξa) := −ξa²θ'(ξa) ≥ m− > 0, with t+ ξa < m−. Then ξ1 < ∞, and

- ξ1 ≤ ξb := (1/ξa − t+/m−)^−1;
- θ(ξ) ≥ t− − (M+ − c ξa³/3)(1/ξa − 1/ξ) − c(ξ² − ξa²)/6 for ξ up to ξ1, where c = t+^n and
  M+ ≥ m(ξa);
- m1 lies in [m−, M+ + c(ξb³ − ξa³)/3].

*Proof.* m is increasing, θ ≤ t+ on [ξa, ξ1], and θ' = −m/ξ². Integrate. ∎

**Certified computation (R1, `src/r1_lohner.py`).** Interval Taylor method of order 14 with QR-Lohner
wrapping control, in python-flint arb ball arithmetic at 160 bits:

- The state is (θ, θ', n). The index n is an interval parameter, so one run certifies a whole
  n-interval.
- Lagrange remainders come from a verified a-priori box (a Picard inclusion test).
- The mean-value Jacobian is computed by forward-mode differentiation of the Taylor recurrence over
  the full box.
- Steps are dyadic, so the time grid is exact.

Results:

- **Covering.** n ∈ [1, 4.9] in 41 pieces and [4.9, 4.97] in 8 pieces
  (`out/r1_cover_*.jsonl`). Points n = 4.98 and 4.99 are certified as well.
- **Sanity checks.** For n = 1 (k = −1/2, θ = sin ξ/ξ) the enclosure contains ξ1 = π and m1 = π.
  For n = 1.5 (k = 0) the result lies inside the range already proven in arXiv:2412.01544.

| k | n | ξ1 | m1 | λ | ρ*(0) |
|---|---|---|---|---|---|
| −1/2 | 1 | 3.14159 ± 3.6e−6 | 3.1416 ± 2.3e−5 | 1.0000 ± 5.4e−6 | 0.78540 ± 6.6e−6 |
| 0 | 1.5 | 3.6538 ± 5.4e−5 | 2.7141 ± 5.3e−5 | 1.3462 ± 4.1e−5 | 1.4302 ± 3.9e−5 |
| 1/2 | 2 | 4.3529 ± 3.8e−5 | 2.4110 ± 7.7e−5 | 1.8054 ± 4.0e−5 | 2.722 ± 2.2e−4 |
| 1 | 2.5 | 5.3553 ± 6.3e−5 | 2.187 ± 3.0e−4 | 2.448 ± 5.9e−4 | 5.588 ± 4.9e−4 |
| 3/2 | 3 | 6.89685 ± 2.3e−6 | 2.018236 ± 4.1e−7 | 3.41727 ± 5.3e−6 | 12.9351 ± 2.2e−5 |
| 2 | 3.5 | 9.53581 ± 8.0e−6 | 1.890557 ± 4.3e−7 | 5.04391 ± 5.6e−6 | 36.4983 ± 5.8e−5 |
| 5/2 | 4 | 14.9715 ± 5.3e−5 | 1.797230 ± 5.5e−7 | 8.3303 ± 5.2e−5 | 148.589 ± 3.1e−4 |
| 3 | 4.5 | 31.8365 ± 6.2e−5 | 1.73780 ± 2.1e−6 | 18.3200 ± 3.1e−5 | 1477.63 ± 6.4e−3 |

## Theorem B: proof

The in-plane potential of a radial surface density is U(r) = −2π ∫_0^∞ S(κ) J0(κr) dκ, where
S(κ) = ∫_0^∞ Σ(s) J0(κs) s ds. This follows because the 2-D Fourier transform of 1/|x| is 2π/|κ|.
Take Σ = σ0(1 − s²)^(1/2) on the unit disk.

- **Hankel transform.** Sonine's integral (DLMF 10.22.19, with t = sin θ) gives
  S(κ) = σ0 (π/2)^(1/2) J_{3/2}(κ) κ^(−3/2).
- **Potential.** The Weber–Schafheitlin integral (DLMF 10.22.56, λ = 3/2) gives:
  - U(r) = −(π²σ0/2)(1 − r²/2) for r ≤ 1;
  - U(r) = −(2πσ0/3) r^(−1) ₂F₁(1/2, 1/2; 5/2; r^(−2)) for r ≥ 1.

  The exterior expression is strictly increasing in r, because the series has positive
  coefficients. Rescaling to radius R: U is quadratic on [0, R], U(R) = −π²σ0R/4, and U > U(R)
  for r > R.
- **Choice of R.** Choose R so that U(R) = E0 and the mass is 2πσ0R²/3 = M. This gives the R and σ0
  stated above.
- **Velocity integral.** At a point x ≠ 0, reflect v across the line through x. This preserves |v|
  and reverses L_z, so the odd part g contributes nothing. Therefore
  ρ~(x) = ∫(E0 − |v|²/2 − U)_+^(−1/2) dv = 4π (E0 − U(r))_+^(1/2).
- **Fixed point.** Inside the disk, E0 − U = (π²σ0/(4R))(R² − r²); outside, E0 − U < 0. So
  ρ~ ∝ Σ*, and normalizing to mass M returns Σ*. ∎

Numerical cross-checks (`src/r1_disk.py`, `out/r1_disk.json`), using 40-digit mpmath:

- **Potential.** The closed form agrees with the elliptic-integral formula (UK) of arXiv:1406.7163
  to 3.8e−22 at 11 radii.
- **Fixed point.** At the Fig. 1 mass and cut-off (M = 0.3, E0 = −0.1): R = 3.5343,
  σ0 = 0.011467, and max|T(Σ*) − Σ*| = 6.5e−24.
- **Rotating ansatz.** Direct 2-D velocity quadrature with g = sign(L_z) reproduces 4π(E0 − U)^(1/2).

## Red team (R2) and replay (R3)

See `check_output.txt`. In summary:

- **Rigorous R2** (`src/r2_monotone.py`) uses a different library and a different method:
  mpmath.iv and a monotone-operator enclosure. Because F(θ) = 1 − K[(θ_+)^n] reverses order,
  alternating two-sided piecewise-constant bounds enclose θ. There is no Taylor series or Lohner
  step. It re-certifies ξ1 < ∞ for n = 1, 1.5, 2, 2.5, 3, 3.5, 4, with enclosures that overlap R1's.
  With n as an interval (`src/r2_cover.py`), it independently covers the continuum n ∈ [2, 3]
  (k ∈ [1/2, 3/2]) in 21 contiguous pieces. It is a first-order method and cannot reach n = 4.5, so
  n ∈ (3, 4.97] rests on R1, with R2 point checks at 3.5 and 4.
- **Non-rigorous R2** (`src/r2_checks.py`):
  - Lane–Emden is solved with mpmath odefun and the paper's operator T is applied literally
    (potential by quadrature of ρ*, then c_k(−1 − U)_+^n, then normalization). This confirms
    T(ρ*) = ρ* and U(1) = −1.
  - The disk potential is recomputed by a direct 2-D polar quadrature without elliptic integrals.

## Reproduce

```
python -m venv .venv && .venv/bin/pip install python-flint==0.9.0 mpmath==1.4.1 numpy
python submission/src/replay.py > check_output.txt   # R3 certified replay (~11 min, 1 core); last line {"valid": true, ...}
```

## Sources (all opened)

- H. Andréasson, M. Kunze, G. Rein, *Steady states of the spherically symmetric Vlasov–Poisson
  system as fixed points of a mass-preserving algorithm*, arXiv:2412.01544 (v1 source read).
- H. Andréasson, G. Rein, *On the rotation curves for axially symmetric disk solutions of the
  Vlasov–Poisson system*, arXiv:1406.7163 (source read: ansatz (4.1), Remark (a), eq. (UK), Fig. 1).
- NIST DLMF §10.22, https://dlmf.nist.gov/10.22 (eqs. 10.22.19, 10.22.56).
- Catalog entry PC-2452 in https://openrsi.foundation/openrsi-physics/data/commons_founding.json.

The Kalnajs disk is attributed through the mention in arXiv:1406.7163. Kalnajs (1972) and Binney &
Tremaine were not opened.
