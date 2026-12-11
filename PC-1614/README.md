# PC-1614: BCC is a certified strict local minimiser in the two-point class, and in every m-point class for m ≤ 36

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/526

**Problem.** PC-1614 (posed in Muratov–Novaga, arXiv:2610.29732, Sec. 7): does the unit-density body-centred cubic
lattice minimise the neutral periodic Coulomb (jellium) energy per charge over all periodic configurations made of
m translates of a lattice L of covolume m, first for m = 2 (which contains HCP), then for each finite m?

**Claim: partial result (local).** The global question stays open. What is proved:

1. **Two-point class (m = 2), every representation.** BCC sits in the two-point class in 7 ways, one for each
   index-2 sublattice L0 of BCC: the simple-cubic sublattice (type H) and six others (type N). In the
   8-parameter chart below, BCC is a critical point at each of the 7 representations. The 8×8 Hessian is positive
   definite, certified with interval arithmetic:
   - λ_min(Hess) > 0.1084741736364 (type N) and λ_min(Hess) > 0.1579017883853 (type H).
   - The Hessian splits into a strain block and a relative-displacement block:
     - Strain block: diag(λ_E, λ_E, λ_T, λ_T, λ_T) with λ_E = 0.157901788385525… and λ_T = 1.178492809100290…
       (the same for all 7 representations).
     - Displacement block: D(k0)/2, where D is the dynamical matrix of the bcc one-component plasma at the zone-boundary
       wavevector k0 of the representation. For type H it equals (2π/3)·I exactly. For type N its eigenvalues are
       0.108474173637, 0.756000760217 and 5.418710373326.
   - There are no zero modes: the chart already quotients out rotations and translations.

   So BCC is a strict local minimiser of the two-point energy, up to isometries.
2. **Explicit neighbourhood (m = 2).** In the chart, E(θ) > E(BCC) for every θ with 0 < |θ| < 2.96·10⁻⁴, at every
   representation. This uses a rigorous bound on third derivatives on the ball |θ| ≤ 0.005, computed for the H-type
   and the N1-type representation. The other N types follow by O_h symmetry: the bound uses only |x|, coset membership
   and |q0|, and O_h permutes these. The bound takes μ = 0.10847 for both types. The radius is explicit but small,
   because the term-wise bound is crude.
3. **Every m ≤ 36.** For every 2 ≤ m ≤ 36 and every period sublattice L0 ⊂ BCC of index m, BCC is a strict local
   minimiser of the m-point energy. This follows from the block structure (Lemma 4) and certified positivity of D(k)
   at all 11,223 O_h-classes of k ∈ (1/m)Λ* \ Λ*, 2 ≤ m ≤ 36. The smallest certified eigenvalue is 0.0015122 at
   k = (1/72, 1/72, 0) (m = 36).

**Not proved.** The global comparison in the two-point class (HCP, other non-Bravais crystals far from BCC), m > 36,
and a single certificate for all m. The last one needs D(k) > 0 on the whole Brillouin zone. There the slow shear
eigenvalue vanishes like 1.557|q|² next to the plasma mode, so the neighbourhood of Γ needs its own analytic
treatment. Float evidence (not certified) is included: a 1/60 grid of the irreducible wedge gives
min λ_min(D(q))/|q|² ≈ 0.689, attained at N, and a random multistart over the full 8-parameter two-point class found
nothing below BCC.

**Relation to known results.** Through Lemma 4, the result is the interval-certified form of a classical fact of
lattice dynamics: the bcc Coulomb crystal (one-component plasma) is dynamically stable. Its static shear constants are
positive (Baiko 2011, Table 1, which reports agreement with Fuchs 1936), and its phonon spectrum has long been computed
to be positive on the Brillouin zone away from Γ (for example Baiko–Potekhin–Yakovlev 2001). Taken as numerical facts,
these two give strict local minimality in the m-point class for every m, not only for m ≤ 36. None of that work is a
rigorous certificate. What this package adds is (i) interval-arithmetic certification of the numbers involved (λ_E,
λ_T, D(N), and D(k) at all 11,223 classes up to m = 36) and (ii) an explicit two-point neighbourhood of radius
2.96·10⁻⁴ in the chart. That radius is loose by roughly 100×: the independent referee measured third directional
derivatives of at most about 6 at BCC, against the bound M3 ≈ 1100. The global question (Muratov–Novaga, Sec. 7) stays
open.

Prior rigorous work does not contain the result. Muratov–Novaga prove the Bravais case and pose the two-point and
m-point comparisons as open. Bétermin (arXiv:1611.07798) treats local optimality of cubic lattices among Bravais lattices
only, and for other energies (theta functions, Lennard-Jones type). Coulangeon–Schürmann are the closest work on local
optimality among periodic sets, and neither of their papers applies here:
- Their 2012 criterion (arXiv:1005.4373) needs a lattice whose shells are spherical 4-designs. BCC fails it: its first
  shell, the 8 cube vertices, has mean x₁⁴ = 1/9, where a 4-design on S² needs 1/5. It also covers other potentials
  (inverse powers |x|⁻ˢ with s > d/2, and Gaussians for large c), not the Coulomb case s = 1 with a neutralising
  background. Their Thm 4.4(1) does give criticality of BCC among periodic sets for completely monotone potentials, the
  analogue of the criticality part of Lemmas 1 and 4.
- Their 2018 paper (arXiv:1802.02072) computes Hessians on 2-periodic sets, the method used here, but only in the
  Gaussian core model, where it notes bcc as numerically optimal in 3D for small c.

## Functional and chart

We work at density 1 with Ewald parameter α = √π, in the normalisation of Muratov–Novaga eq. (12): E = 2 × (energy per
charge). For a cell lattice L of covolume 2 and the points {0, a}:

    E(L,a) = -3 + Σ'_{p∈L} f(|p|) + Σ_{p∈L} f(|p+a|) + (1/2π) Σ_{q∈L*\0} (1 + cos 2π q·a) g(|q|),
    f(r) = erfc(√π r)/r,   g(q) = e^{-π q²}/q².

For a Bravais lattice this is Muratov–Novaga's E(L). At BCC, E = −2.888461503053940127… (their value: −2.888461503).
The general m-point formula, with |S(k)|², is used in R2.

Write BCC as Λ = s·Λ_int, with s = 2^{-2/3} and Λ_int = {m ∈ ℤ³ : m₁ ≡ m₂ ≡ m₃ mod 2}. Its index-2 sublattices are
L0 = {x ∈ Λ : k0·x ∈ ℤ}, one for each of the 7 classes k0 ∈ ½Λ*/Λ*:

- type H: k0 = (½,0,0) in integer units, so L0 is the simple-cubic sublattice;
- type N: k0 = (¼,±¼,0), (¼,0,±¼), (0,¼,±¼).

The chart is θ = (t,u) ∈ ℝ⁸ with L = exp(ε(t))·L0 and a = exp(ε(t))·a0 + u. Here ε(t) = Σ t_α E_α, where E_1..E_5 is
a Frobenius-orthonormal basis of symmetric traceless matrices: diag(1,−1,0)/√2, diag(1,1,−2)/√6 and the three
off-diagonal (e_ie_j+e_je_i)/√2.

Every two-point configuration whose lattice is close to L0 modulo rotation, and whose a is close to a0 modulo L, has
the form R·(chart point) + translation, by the polar decomposition of the basis change. The energy is invariant under
rotations and translations. So a neighbourhood of 0 in the chart is a neighbourhood of this representation of BCC in
the configuration space. "Near BCC" means near one of these 7 representations in this sense: (L mod rotations,
a mod L).

## Lemmas (exact; proofs short)

**Lemma 1 (critical point and block structure, m = 2).** 2a0 ∈ L0. The map x ↦ −x sends L ∪ (L+a) to L ∪ (L−a),
and E(L, a0(L)+u) = E(L, a0(L)−u) for a0(L) = exp(ε)a0, because −a0(L) ≡ a0(L) mod L. So E is even in u for every t.
Hence ∂_u E = 0 and ∂_t∂_u E = 0 at u = 0. At u = 0 the configuration is the Bravais lattice exp(ε)Λ. The cubic group
fixes Λ, and the gradient in the traceless strains is an O_h-invariant traceless symmetric matrix, so it is 0. By
Schur's lemma the strain block is diag(λ_E·I₂, λ_T·I₃) on E_g ⊕ T_2g, and it does not depend on L0.

**Lemma 2 (displacement block).**

    ∂²E/∂u∂u = Σ_{x∈L0+a0} ∇∇f(x) − 2π Σ_{q∈L0*\0} σ(q) q qᵀ g(|q|) = D(k0)/2,

where σ = cos 2πq·a0 = ±1, and

    D(k) = Σ_{R∈Λ\0} ∇∇f(R)(1 − cos 2πk·R) + 4π Σ_{γ∈Λ*, k+γ≠0} P(k+γ)e^{−π|k+γ|²} − 4π Σ_{γ∈Λ*\0} P(γ)e^{−π|γ|²},

with P(v) = vvᵀ/|v|². This is the textbook dynamical matrix of the one-component plasma (unit mass and charge).

**Lemma 3 (Kohn sum rule; H point).** tr D(k) = 4π for every k ∉ Λ*. Proof: for R ≠ 0, Δf(R) = 4π e^{−π|R|²}
(Gaussian screening charge), and tr P = 1. Poisson summation gives Σ_γ e^{−π|k+γ|²} = Σ_R e^{−π|R|²} cos 2πk·R
(covolume 1), and the cosine sums cancel. At k = H every element of O_h fixes k modulo Λ*, since 2H and H − gH lie
in Λ*. So D(H) commutes with O_h, hence D(H) = (4π/3)·I, and the H-type displacement block is (2π/3)·I exactly.

**Lemma 4 (all m).** Take an m-point configuration near BCC with period lattice L0 of index m, in the chart
L = exp(ε)L0, x_j = exp(ε)x_j0 + u_j, u_1 = 0 (5 + 3(m−1) parameters). Then:

- The gradient is 0, and the strain/displacement block is 0, because every site is an inversion centre of every
  strained BCC lattice, so ∂_{u_j}E ≡ 0 along u = 0.
- The strain block is the Bravais one of Lemma 1.
- The displacement block is the Bloch form 2 Σ_{k∈L0*/Λ*, k≠0} ũ(k)* D(k) ũ(k), with ũ(k) = (1/m) Σ_j u_j e^{−2πik·x_j0}.
  (For m = 2 this gives D(k0)/2, as in Lemma 2. The docstring of `submission/kpoints_certify.py` writes the factor as
  m; the correct factor is 2. Positivity, the only thing the certificate uses, does not depend on it. The script is
  left unchanged so that it stays byte-identical to the version that was replayed and refereed.)
  Since u_1 = 0, this form is positive definite iff D(k) > 0 for every nonzero k ∈ L0*/Λ*.
- Every such k lies in (1/m)Λ*.

D is Λ*-periodic and satisfies D(gk) = g D(k) gᵀ for g ∈ O_h. So it suffices to check one representative per
O_h-orbit in the irreducible wedge {k_x ≥ k_y ≥ k_z ≥ 0, k_x + k_y ≤ ½} (integer units).

Lemmas 1, 2 and 4 are also checked numerically. R1 encloses the gradient and the mixed block in balls of radius
3·10⁻⁴⁸ around 0. R2 compares D(k0)/2 with the finite-difference Hessian. r2_m3_check.py compares the m = 3 Bloch
form with an 11-parameter finite-difference Hessian.

## Certificates

**R1** (`submission/r1_hessian.py`, python-flint arb, 256 bits, cut-off radius 6.5):

- Hessian entries come from analytic second derivatives of every summand.
- Rigorous tail: all points lie in sℤ³ (real space) or (1/4s)ℤ³ (reciprocal space). Then
  #{|x| < ρ} ≤ (2ρ/h + 1)³, and every summand is at most 100ρ⁴e^{−πρ²} for ρ ≥ 1.2 (derived below, in "Tail-bound
  inequalities"). The bound per entry is 3.0·10⁻⁴⁸.
- Interval LDLᵀ of each 8×8 Hessian has all pivots > 0. A second LDLᵀ of Hess − μI, with μ just below the numerical
  λ_min, certifies λ_min > μ.

**Radius** (`submission/r1_radius.py`): the bound is M3 ≤ 1099.0 on |θ| ≤ 0.005. It uses
‖dⁿ/dsⁿ exp(A+sB)‖ ≤ ‖B‖ⁿe^{‖A‖}, the radial derivative bounds |f′|, |f″|, |f‴| (erfc and e^{−πr²} are decreasing),
and Leibniz/Faà di Bruno for the reciprocal terms, with Cauchy–Schwarz for |τ|² + |v|² = 1. Terms with |x| or |q0| ≥ 9
are bounded by 10⁶ρ⁶e^{−0.9πρ²} each ("Tail-bound inequalities" below). Then
E(θ) − E(0) ≥ (μ/2)r² − (M3/6)r³ > 0 for r < 3μ/M3 = 2.96·10⁻⁴.

**All m ≤ 36** (`submission/kpoints_certify.py`): arb at 128 bits, cut-off 5.0, entry error ≤ 8·10⁻²⁶. The k-points
are exact rationals, and the phases use cos_pi of exact rationals. Each 3×3 D(k) gets an interval LDLᵀ.

| m range | classes | all positive definite | smallest eigenvalue |
|---|---|---|---|
| 2–26 | 3450 | yes | 0.0028942 at (1/52,1/52,0) |
| 27–32 | 3871 | yes | 0.0019130 at (1/64,1/64,0) |
| 33–36 | 3902 | yes | 0.0015122 at (1/72,1/72,0) |

**R2** (independent, `submission/r2_check.py`): mpmath at 40 digits, the general m-point Ewald energy with |S(k)|²,
α = 1.2, period bases found by integer search, and the Hessian by central finite differences of the energy
(h = 10⁻⁹). Separately, the textbook D(k) is computed with α = 1. Results for all 7 representations:

- E(BCC) is identical to 30 digits.
- The finite-difference Hessian agrees with R1 to 3.9·10⁻¹⁸ in every entry, which is the finite-difference
  truncation level h² = 10⁻¹⁸ (`compare_r1_r2.py`, 30-digit comparison).
- D(k0)/2 equals R1's H_uu to 4·10⁻²², the precision of the stored strings.

`r2_m3_check.py` checks Lemma 4 at m = 3.

**R3** (`check_output.txt`): a clean replay of R1, the radius bound, the R1/R2 comparison and all k-point
certificates, from the files in submission/ in a fresh directory.

**Literature cross-check of the strain block.** Baiko, arXiv:1104.0173, Table 1 (static bcc Coulomb lattice, units
nZ²e²/(2a_l), n·a_l³ = 2) gives the pre-stressed effective coefficient A = −P + S₁₁₁₁ − S₁₁₂₂ = 0.19894377 and
S₁₂₁₂ = 0.74240395, and reports that these agree with Fuchs (1936). Fuchs was not opened here. In our units the scale
factor is 2^{−4/3}, and λ_E/2 corresponds to A, λ_T/4 to S₁₂₁₂:
- S₁₂₁₂·2^{−4/3} = 0.2946232028 against λ_T/4 = 0.2946232023: agreement to all printed digits.
- A·2^{−4/3} = 0.0789508874 against λ_E/2 = 0.0789508942: agreement to 7 significant digits. Converted to Baiko's
  units, ours is 0.198943787 against the table's 0.19894377.

## Tail-bound inequalities

Each certificate sums the terms with |x| < R explicitly (R = 6.5 in R1, 5.0 for the k-points, 9 in the radius bound)
and bounds the rest shell by shell. The shell ρ ≤ |x| < ρ + 1, with ρ = R + j, holds at most (2(ρ+1)/h + 1)³ points
of the grid hℤ³ + c that contains the summation set. Real space lies in sℤ³ (s = 2^{−2/3}). The reciprocal sums of R1
and of the radius bound lie in (1/4s)ℤ³, and k + Λ* and Λ* lie in translates of (1/2s)ℤ³. Every summand in the shell is
at most T(ρ), for a function T that decreases on the range used. What has to be proved is the summand inequality and
the monotonicity of T, for the two choices of T.

**Common bounds.** For z > 0, erfc z ≤ e^{−z²}/(z√π), so erfc(√π r) ≤ e/(πr) with e = e^{−πr²}. For
f(r) = erfc(√π r)/r this gives

    |f| ≤ e/(πr²),   |f′| ≤ e(2/r + 1/(πr³)),   |f″| ≤ F₂(r) := e(4π + 4/r² + 2/(πr⁴)).

The Hessian ∇∇f(|x|) = f″ x̂x̂ᵀ + (f′/r)(I − x̂x̂ᵀ) has operator norm at most F₂, because the bound on |f′|/r is
termwise below F₂. For h(Q) = e^{−πQ}/Q, with Q = |q|² and e = e^{−πQ}, |h′| = e(π/Q + 1/Q²) and
|h″| = e(π²/Q + 2π/Q² + 2/Q³). The strain basis is Frobenius-orthonormal, so ‖E_a‖ ≤ 1 and
‖(E_aE_b + E_bE_a)/2‖ ≤ 1 in operator norm. Hence |E_a x| ≤ |x|, |∂_aQ| = 2|q·E_a q| ≤ 2Q and |∂_a∂_bQ| ≤ 4Q.

**R1 and the k-points: every summand with |x| = r ≥ 1.2 is at most B(r) = 100r⁴e^{−πr²}.** Since
B′(r) = 100r³e^{−πr²}(4 − 2πr²) < 0 for r > (2/π)^{1/2} ≈ 0.80, B decreases. For r ≥ 1.2, 1/r² ≤ 0.70 and
B(r) ≥ max(144r², 207)·e. The summands:
- R1, real space. A strain direction moves x by E_a x and a u-direction by a unit vector. Energy |f| ≤ 0.23e. Gradient
  |f′|r ≤ 2.3e. Hessian, strain–strain: F₂r² + |f′|r ≤ e(4πr² + 6 + 3/(πr²)) ≤ 17.2r²e. Strain–u (F₂r) and u–u (F₂)
  are smaller, since r > 1.
- R1, reciprocal space, with weight (1 + σ)/2π ≤ 1/π. Energy ≤ 0.23e. Gradient (1/π)|h′|·2Q ≤ 2.5e. Strain–strain
  (1/π)(|h″|(2Q)² + |h′|·4Q) = e(4πρ² + 12 + 12/(πρ²)) ≤ 22.8ρ²e. Strain–u is exactly 0 (sin πℤ = 0). u–u:
  2π|q_iq_k|h ≤ 2πe.
- Entries of D(k). Real space: 2F₂ ≤ 31.4e, since |1 − cos| ≤ 2 and F₂ ≤ 15.7e. Reciprocal space and the constant C0:
  4π|P_ij|e ≤ 4πe, since |P_ij| ≤ 1.

The largest of these is 22.8ρ²e ≤ 0.16·B(ρ). The referee's independent grid check, with looser majorants, gives at most
0.226. The code sums 60 shells. Beyond them ρ > 60, and the shell count is at most (6ρ)³ on every grid used (each has
h ≥ 1/4s ≈ 0.40), while 216ρ³B(ρ) = 21600ρ⁷e^{−πρ²} ≤ e^{−ρ²}. Consecutive terms e^{−(R+j)²} fall by a factor below e^{−121}, so the remainder
is at most 2e^{−(R+60)²}, which is what the code adds.

**Radius bound: for ρ ≥ 9 and δ ≤ 0.01, every summand of `r1_radius.py` with |x| ≥ ρ or |q0| ≥ ρ is at most
T(ρ) = 10⁶ρ⁶e^{−0.9πρ²}.** T decreases for ρ > (6/(1.8π))^{1/2} ≈ 1.03. Let x ≥ 9 stand for |x| or |q0|.
- The decreasing factors are evaluated at lo = e^{−δ}x − δ ≥ 0.98x or Q_lo = e^{−2δ}x² ≥ 0.98x². So each exponential is
  at most e^{−0.96πx²}, and every negative power of lo or Q_lo is at most 1.
- The increasing factors are at most: hi ≤ 1.012x; |r′| ≤ (e^{2δ}x² + 1)^{1/2} ≤ 1.017x; |r″|, |r‴| ≤ 1.011x;
  |Q′|, |Q″|, |Q‴| ≤ 2.05x², 4.09x², 8.17x²; |φ′|, |φ″|, |φ‴| ≤ 6.35x, 6.41x, 7.40x.
- Write e = e^{−0.96πx²}. Put into the code's formulas, these give D1 ≤ 2.4e, D2 ≤ 20e and D3 ≤ 99x·e, so the real
  term is at most 105x⁴e. They also give h_n ≤ (1, 4.15, 18.2, 85.5)·e for n = 0..3, so the reciprocal term is at most
  270x⁶e.
- So every summand is at most 300x⁶e^{−0.96πx²} = 3·10⁻⁴e^{−0.06πx²}·T(x) < 10⁻¹⁰·T(x) ≤ T(ρ).

The referee's grid check of the code's own per-term bounds over ρ ∈ [9, 40] gives a largest ratio of 2.5·10⁻¹⁵.
`r1_radius.py` sums 80 shells (up to ρ ≈ 89) and adds no remainder. Beyond that, the shell count is at most (6ρ)³ and
216ρ³T(ρ) ≤ e^{−ρ²}, so the omitted part is below 4e^{−7920} < 10⁻³⁴⁰⁰ for the two grids together. The stated radius
2.96·10⁻⁴ needs only M3 ≤ 3μ/(2.96·10⁻⁴) = 1099.40, while the code gives M3 ≤ 1099.0016 (N1) and 1079.6152 (H), so
the omission cannot change it.

## Float evidence (not a certificate)

- `submission/explore.py`: λ_min(D(q))/|q|² on a 1/60 grid of the irreducible wedge has its minimum 0.6888 at N. Near
  Γ along [110] it is about 1.557, approaching the long-wave value π²λ_E = 1.558 of the slow shear wave.
- `submission/multistart.py`: 2 × 250 random starts over the full 8-parameter two-point class (Nelder–Mead, then
  BFGS). Of 500 local minimisations, none ends below BCC: the lowest excess is −4.4·10⁻¹⁶, which is float noise.
  Final excess over BCC: BCC itself 90; stopped within 10⁻⁵ of BCC 10; FCC level 90; between 1.9·10⁻⁴ and 10⁻³
  (HCP-like and others) 80; other levels 230 (`submission/ms_summary.txt`). Energy checks: FCC is +1.79384·10⁻⁴ above BCC
  (Muratov–Novaga: 1.7938403·10⁻⁴); ideal HCP is +2.938·10⁻⁴. This is weak evidence: a float Nelder–Mead/BFGS
  search.

## Independent referee

An independent red-team referee reviewed the package on 2026-12-11 and found it **sound**. The report is
`redteam_referee.md`; its line numbers refer to the version before this revision. The referee used its own code, which
is not part of this package. It recomputed the Hessians at all 7 representations with a different Ewald parameter
(α = 3/2), chart, strain basis and certification method (Taylor jets, congruence plus Gershgorin), and confirmed the
claimed bounds λ_min > 0.1579017883853 (H) and > 0.1084741736364 (N). It enumerated all classes of (1/n)Λ*/Λ* for
n ≤ 36 and confirmed that the 11,223 classes are exactly the nonzero O_h-orbits. It checked Lemma 4 on a non-cyclic
m = 4 case. This revision applies its fixes: the novelty framing and prior work above, the tail-bound derivations, the
citations, the factor 2 in Lemma 4 and an exact quote in the issue draft. One correction to the report:
A·2^{−4/3} = 0.0789508874, not 0.0789508939, so A agrees with λ_E/2 to 7 significant digits rather than 8.

## Reproduce

    cd submission
    python -I r1_hessian.py 6.5 256          # ~1 min; writes r1_result.json; ends "ALL 7 REPRESENTATIONS CERTIFIED POSITIVE DEFINITE: True"
    python -I r1_radius.py 0.005 0.108474173636
    python -I kpoints_certify.py 26 5.0 128 2 ; python -I kpoints_certify.py 32 5.0 128 27 ; python -I kpoints_certify.py 36 5.0 128 33   # ~11 min each
    python -I r2_check.py H,N1               # R2, ~8 min per representation (also N2,...,N6)
    python -I compare_r1_r2.py
    python -I r2_m3_check.py                 # ~20 min

Requirements: Python 3.11, python-flint 0.9.0, mpmath 1.3.0, numpy, scipy.

## Sources (all opened)

- C. B. Muratov, M. Novaga, *BCC optimality for the three-dimensional Coulomb lattice energy*, arXiv:2610.29732
  (problem source, Sec. 7; normalisation eq. (6), (12); E(L_B) and E(L_F) − E(L_B)). https://arxiv.org/abs/2610.29732
- D. A. Baiko, *Shear modulus of neutron star crust*, MNRAS (2011), arXiv:1104.0173, Table 1 (static bcc elastic
  coefficients A and S₁₂₁₂; the table reports agreement with W. Fuchs (1936), which was not opened).
  https://arxiv.org/abs/1104.0173
- D. A. Baiko, A. Y. Potekhin, D. G. Yakovlev, *Thermodynamic functions of harmonic Coulomb crystals*,
  arXiv:physics/0109018 (bcc/fcc/hcp phonon spectra over the Brillouin zone, Kohn rule; numerical).
  https://arxiv.org/abs/physics/0109018
- L. Bétermin, *Local optimality of cubic lattices for interaction energies*, arXiv:1611.07798 (local optimality among
  Bravais lattices only; abstract read). https://arxiv.org/abs/1611.07798
- R. Coulangeon, A. Schürmann, *Energy minimization, periodic sets and spherical designs*, IMRN 2012, arXiv:1005.4373
  (local optimality among periodic sets for lattices whose shells are 4-designs; full text opened by the referee,
  abstract here). https://arxiv.org/abs/1005.4373
- R. Coulangeon, A. Schürmann, *Local energy optimality of periodic sets*, arXiv:1802.02072 (2018; Commun. Number Theory
  Phys. 2021; Hessians on 2-periodic sets, Gaussian core model; full text opened by the referee, abstract here).
  https://arxiv.org/abs/1802.02072
- Related tracker item: issue #399 (Problem 69: BCC versus sliding square layers), a different, layer-restricted
  family. https://github.com/OpenRSI-Foundation/physics-commons/issues/399

Tools: Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11, python-flint (arb), mpmath, numpy, scipy.
