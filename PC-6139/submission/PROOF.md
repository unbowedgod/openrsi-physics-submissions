# PC-6139: the triangular lattice is the free-scale minimizer for every real exponent pair 5.2 ≤ b < a ≤ 14.5 (and 2 < b < a ≤ 14.5 using [B16]/[B21])

## Statement

For a unit-area planar lattice L and s > 2 write ζ_L(s) = Σ'_{p∈L} |p|^{-s} and

  F_s(L) = s ∂_s ζ_L(s) − ζ_L(s) = −Σ'_{p∈L} (s log|p| + 1) |p|^{-s}.

**Theorem A (computer-assisted, interval-certified).** For every s ∈ [5.2, 14.5] the triangular lattice A₂ is the
unique minimizer of F_s among unit-area planar lattices (up to rotation).

**Corollary B (self-contained range).** For all real exponents 5.2 ≤ b < a ≤ 14.5, and all coefficients c₁, c₂ > 0,
the triangular lattice (at its optimal scale) is the unique global minimizer, up to rotation, of the free-scale
Lennard-Jones type lattice energy E[L] = c₁ ζ_L(a) − c₂ ζ_L(b) over all planar lattices L (determinant free). In
particular this holds for the PC-6139 energy ζ₂(S,a)/a − ζ₂(S,b)/b. This range rests only on Theorem A and the
reduction of [B21, §3.1, §3.3] recalled below.

**Extension to 2 < b < a ≤ 14.5 (relies on [B16], not self-contained).** [B16] = L. Bétermin, *Two-dimensional theta
functions and crystallization among Bravais lattices*, SIAM J. Math. Anal. 48(5):3236–3269 (2016), arXiv:1502.03839
(we read the arXiv source, v. April 2015). Its Theorem 1.2.B.2 states: for V(r) = a₂r^{−x₂} − a₁r^{−x₁} applied to
squared distances (energy Σ' V(|p|²), so |p|-exponents a = 2x₂, b = 2x₁), 1 < x₁ < x₂, any a₁, a₂ > 0, the global
minimizer among all planar lattices is unique and triangular whenever h(x₂) ≤ h(x₁), h(t) = π^{−t} t Γ(t). Since h
decreases on [1, ψ⁻¹(log π) − 1 ≈ 2.6285] (Lemma "Variations of h" there), this covers **every pair
2 < b < a ≤ 2(ψ⁻¹(log π) − 1) ≈ 5.2569** directly. It is a statement about pairs; it does not itself state that A₂
minimizes F_s. [B21, §1] states that Conjecture 1.3 (A₂ minimizes F_s) is proved in [B16] for 2 < s < 5.2569
(citing [B16, Thm 1.2.B.2 and Rmk 6.18]); we have not checked that deduction (the remark numbering of the published
version is not present in the arXiv source we read). Granting it, g_L is strictly increasing on (2, 14.5] and the
argument below gives the conclusion for **all real 2 < b < a ≤ 14.5**. The mixed pairs b < 5.2 < a therefore rely on
that statement of [B21].

**Theorem C (independent certified confirmation of Sun's disproof; not new).** Bétermin's Conjecture 1.3 [B21] ("A₂
minimizes F_s for all s > 2") is false. **This was first shown by D. Sun [S26]** (GitHub repository and Zenodo record,
2026-11-27), with an analytic local disproof (Hess F_s(A₂) negative for all s > 2 + 4/ln(4/3) ≈ 15.904, certified
sign change at s_loc ≈ 15.8847), an analytic global disproof via Z² for all s ≥ 16 (certified crossing
s_{Z²} ≈ 15.8695), an interval-certified rhombic witness at s = 15 (F₁₅ difference < −0.005631), a numerical (not
certified) first crossing on the rhombic arc at s ≈ 14.888, and certified failures of the quotient criterion itself,
e.g. at (α,β) = (32,6), (44,6), (22,11), (24,12), (17,15). Our counterexamples were found independently and agree
with [S26] where they overlap (our s = 15 value −5.631798·10⁻³ matches Sun's witness). What our certificates add:
- an interval-certified counterexample at **s = 14.9** (rhombic z = 0.3531 + 0.93559 i, difference
  −5.566·10⁻⁴ ± 3·10⁻¹⁰), below Sun's lowest certified witness (s = 15);
- combined with Theorem A, the first failure point s* = inf{s ≥ 5.2 : A₂ is not the unique minimizer of F_s} is **certified to lie in
  [14.5, 14.9)**, consistent with Sun's numerical value 14.888.
Our remaining certificates (rhombic at s = 15, 16, 18, 20, 24, 30; Z² at s = 16, 20, 30; A₂ a strict local maximum at
s = 16, 18, 20, 30) are covered by Sun's Theorems 1–3 and are included only as cross-checks. Hence the monotonicity
route of [B21, §3.3] cannot reach exponents above 14.9; for pairs with a > 14.9 the pairwise criterion
Q_{a,b} > a/b must be checked directly (it holds for Bétermin's (k,6), k ≤ 24, and fails for some pairs with
a ≥ 16 by [S26, Thm 4]).

Previously proved planar free-scale pairs (as stated in the sources opened): 2 < b < a ≤ 5.2569 [B16, Thm 1.2.B.2],
(12,6) [B21 Thm 1.1; also via Luo–Wei LW22 at fixed area], (k,6) for k ∈ {14,…,24} [B21 §3.3, floating-point grid,
no code]. Luo and Wei [LW22, Remark 1.3] remark that their method "can be easily adopted" to the general
Lennard-Jones potential with exponents 2s₁ > 2s₂ > 2 (in |p|); this is stated as a remark, without a proof or a list of
covered pairs, and we do not know of a written proof along those lines. We found no prior proof of Corollary B for
other real pairs with a ≤ 14.5, e.g. (12,8), (10,6), (13.5,7.25), (14,10); Sun's work [S26] concerns s ≳ 14.9 and does
not certify Conjecture 1.3 on [5.2, 14.5].

## Why Theorem A implies Corollary B  ([B21, §3.1, §3.3])

By homogeneity (ζ_{√V L}(s) = V^{-s/2} ζ_L(s)) the optimal scale of each shape is explicit and the free-scale
minimizer's shape does not depend on (c₁,c₂) [B21, Thm 2.6]. A₂ is the free-scale minimizer **if**
Q_{a,b}(L) = (ζ_L(a) − ζ_{A₂}(a)) / (ζ_L(b) − ζ_{A₂}(b)) > a/b for all unit-area L ≠ A₂ (denominator > 0 by
Rankin–Cassels–Ennola–Diananda) [B21, §3.1]: this gives V_{a,b} ≥ 1 in the notation of [B21], i.e. A₂ is optimal at
every fixed co-volume V ≤ 1, and the area bound of [B21, Thm 2.6] then gives free-scale optimality. The criterion is
sufficient, not necessary; only this direction is used. With g_L(s) = (ζ_L(s) − ζ_{A₂}(s))/s one has
s² g_L'(s) = F_s(L) − F_s(A₂), so Theorem A gives g_L strictly increasing on [5.2,14.5], hence g_L(a) > g_L(b), i.e.
Q_{a,b}(L) > a/b [B21, §3.3]. Uniqueness: strict inequality for every L ≠ A₂.

## Proof of Theorem A (what the code certifies)

Shapes: z = x + iy in the fundamental domain D = {0 ≤ x ≤ ½, x²+y² ≥ 1}; |p|² = q(m,n) = |mz+n|²/y. Let σ = s/2 and
Φ(x,y,σ) = F_{2σ}(z) − F_{2σ}(ρ), ρ = e^{iπ/3}. We show Φ > 0 on (D∖{ρ}) × [2.6, 7.25]. All arithmetic is Arb ball
arithmetic (python-flint 0.6.0); every truncation has an explicit rigorous bound.

1. **Exact representation (Ewald / Chowla–Selberg).** Since the dual of a unit-area planar lattice is a rotation of
   it, π^{-σ}Γ(σ)ζ_L(2σ) = 1/(σ−1) − 1/σ + Σ' [U(σ,πq) + U(1−σ,πq)], U(a,λ) = ∫₁^∞ t^{a−1}e^{−λt}dt.
   Hence Φ = c(σ)·W with c = π^σ/Γ(σ) and W = A(σ)ΔS + σΔT, A = σ(log π − ψ(σ)) − 1,
   T = Σ'[V(σ,·) − V(1−σ,·)], V = ∂_aU. The lattice-independent constants cancel. Integrals I_k(a,λ) =
   ∫₁^∞(log t)^k t^{a−1}e^{−λt}dt are computed by Arb's rigorous quadrature (acb.integral, holomorphy guarded for
   Re t > 0) on [1,T] plus the tail ∫_T^∞ ≤ Γ(N+1,λT)/λ^{N+1}. Lattice points with λ = πq > 38 are bounded by the
   counting estimate #{p : |p|² ≤ t} ≤ (2√t/r₁ + 1)² (disjoint discs), giving
   Σ_{λ_p>L₀} λ_p^j ∫₁^∞ t^K e^{−λ_p t}dt ≤ κ[jΓ(j+K+2,L₀) + Γ(j+K+3,L₀)]/((K+1)L₀^{K+1}).
   Value, gradient and Hessian of Φ (in x, y, σ) at a point follow by differentiating under the integral
   (∂_λ I_k(a) = −I_k(a+1), ∂_a I_k = I_{k+1}) and the chain rule for c(σ).
2. **Third derivatives over a box.** Direct sum: F = Σ' G(log q, σ), G(L,σ) = −(σL+1)e^{−σL}, all third
   derivatives in closed form (Faà di Bruno through L = log q), interval-evaluated over the box for q ≤ 60; the
   rest bounded using |q_i| ≤ 2q/y, |q_ij| ≤ 2q/y², |q_ijk| ≤ 6q/y³ and Σ_{q_p>Q₀}(log q_p)^k q_p^{-σ} ≤
   κ(σ_max+k)∫_{Q₀}^∞(log t)^k t^{-σ_min}dt (closed form).
3. **Taylor model.** On a box with centre c and half-widths h: Φ ∈ Φ(c) + ∇Φ(c)·h + ½hᵀH(c)h +
   (1/6)Σ_{ijk}D³_{ijk}(box)h_ih_jh_k. A box is certified when the lower end is > 0.
4. **Branch and bound** (bnb.py) over [0,½] × [0.8125, 2] × σ-slabs of width 0.1, adaptive bisection; boxes lying
   entirely inside |z| < 1 are outside D and skipped (points of such boxes that are in D are covered by other
   boxes; points not in D are images of points of D, so positivity there is not needed).
5. **Large y** (largey.py, y ≥ 2): row m = 0 is exact,
   2y^σ[(σ log y − 1)ζ(2σ) + 2σζ'(2σ)]; rows m ≠ 0 have q ≥ m²y ≥ 1 and contribute at least
   −(2σ/e + 1)[2y^{−γ}ζ(2γ) + 2B y^{1−γ}ζ(2σ−2)], γ = σ − ½, B = √π Γ(σ−1)/Γ(σ−½). The bound is increasing in y for
   y ≥ 2 and positive at y = 2 for all σ ∈ [2.6, 7.25]; and F(ρ) < 0 because every |p| > 1 in A₂.
6. **Near ρ** (local.py): Φ(ρ,σ) = 0 and ∇_{x,y}Φ(ρ,σ) = 0 for every σ (z ↦ 1 − 1/z fixes ρ, acts as rotation by
   2π/3 on the tangent plane, and F_s is modular-invariant). The Ewald data are computed at the dyadic point
   p_f = (½, fl(√3/2)); the exact offset δ = √3/2 − fl(√3/2) ≈ 5.0·10⁻¹⁷ is enclosed in Arb and carried by the mean
   value theorem: H(ρ,σ) ∈ H(p_f,σ_c) + D³_{··σ}·(σ − σ_c) + D³_{··y}·δ, with D³ enclosed over a box B containing p_f
   and N = ρ + [−R,R]², R = r + 10⁻¹⁴ (so N also contains the float square that bnb.py skips). With μ a Gershgorin
   lower bound of the spatial Hessian at ρ over the σ-slab and M = Σ multiplicity·|D³| over B, Φ ≥
   |h|_∞²(μ/2 − M|h|_∞/6) > 0 on N∖{ρ} whenever R < 3μ/M. Used r = 0.005 (main) / 0.004 (replay);
   local_recheck.py re-runs this for every recorded slab with each run's cutoffs (all pass; smallest margin
   3μ/M − R = 6.3·10⁻⁴).

**Trusted base.** Rigor rests on python-flint 0.6.0 (Arb ball arithmetic, including acb.integral, digamma/polygamma,
zeta and incomplete gamma) and on the correctness of the scripts in this directory.

## References (opened)
- [B21] L. Bétermin, Optimality of the triangular lattice for Lennard-Jones type lattice energies: a
  computer-assisted method, arXiv:2104.09795 (v3, 2023).
- [B16] L. Bétermin, Two-dimensional theta functions and crystallization among Bravais lattices, SIAM J. Math.
  Anal. 48(5):3236–3269 (2016), arXiv:1502.03839 (arXiv source read: Thm 1.2.B.2, its proof, Lemma "Variations of h").
- [S26] D. Sun, Disproof of Bétermin's Conjecture on the Derivative Functional of the Two-Dimensional Epstein Zeta
  Function and Sharp Breakdown of Triangular Optimality for Steep Lennard–Jones Potentials, 2026,
  https://github.com/moyu474/betermin-conjecture-disproof, Zenodo DOI 10.5281/zenodo.24585656 (README and
  code/results.json read; not peer reviewed as far as we know).
- [LW22] S. Luo, J. Wei, On minima of difference of Epstein zeta functions and exact solutions to Lennard-Jones
  lattice energy, arXiv:2212.10727 (Remark 1.3 read in the arXiv source).
- X. Blanc, M. Lewin, The crystallization conjecture: a review, arXiv:1504.01153 (abstract).
- S. Luo, J. Wei, On minima of 3D Lennard-Jones lattice energy…, arXiv:2611.19696 (abstract).
