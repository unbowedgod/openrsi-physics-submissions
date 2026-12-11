# PC-1614 red-team referee report

Date: 2026-12-11 (ET). Package reviewed: `submissions/PC-1614/` (not modified; all 35 SHA256SUMS entries still verify).
Referee code and outputs: `work/PC-1614/redteam/` (own code; single core; well under 1.5 GB). Nothing was posted anywhere.
No Codex/GPT was used.

## Verdict

**SOUND.** I could not break the mathematics or the certificates. Everything claimed holds, and I re-derived the main
numbers independently. There are fixable presentation issues. The most important one is novelty framing, not
correctness: the result is the interval-certified form of a classical physics fact (the dynamical stability of the bcc
Coulomb crystal), and the package does not say so plainly (README.md:145-147, 178-179; issue_draft.md:4, 11).

The only weak spot in the written proof is two summand inequalities that the tail bounds rest on. The package asserts
them with "see README", but the README gives no derivation (r1_hessian.py:76-77, r1_radius.py:67; stated at
README.md:113). Both are true with wide margin (checked below), so this is a documentation gap and not a soundness gap.

## 1. Setup

**Energy.** The catalog entry PC-001614 (opened, from `commons_founding.json`) asks about identical point charges with
1/r repulsion, a uniform neutralising background, number density 1, periodic configurations made of m distinct translates
of a lattice L with cell volume m, and the Ewald energy per charge. The question is **global**: "Does BCC minimize this
energy over the whole two-point-basis class ... and does the result extend to each finite m ≥ 2?" (status open, E1).

- The package uses E = 2 × energy per charge, the normalisation of Muratov–Novaga eq. (17)/(20): E(L) = H_{1/2}(Y) − 3 =
  Σ' erfc(√π|p|)/|p| + (1/π) Σ' e^{−π|q|²}/|q|² − 3 (opened, arXiv:2610.29732 Sec. 2).
- I re-derived the two-point Ewald formula from the general m-point Ewald energy: self term −2α/√π, background −π/α²,
  and |S(q)|² = 2 + 2cos 2πq·a. It agrees with README.md:45-46 at α = √π.
- A positive constant factor does not change the optimisation.

**Density and strain count.** The problem fixes the density, so the strain must preserve volume. The 6 symmetric strains
minus 1 volume direction give 5; with traceless ε, det exp(ε) = 1. The relative position adds 3. That makes the 8 the
problem asks for; Muratov–Novaga Sec. 7 also says "five lattice-shape parameters and three relative-position parameters".

**Chart and zero modes.**
- **Rotations** are removed by polar decomposition: L = R·exp(ε)·L0 with ε symmetric.
- **Translations** are removed by fixing the first point at 0.
- **Relabelling** the two points maps u to −u. Because 2a0 ∈ L0, the energy is even in u (Lemma 1). This is a Z2
  symmetry of the chart, not a zero mode.
- The chart has finite self-symmetries (the point group of L0), which does not matter for strict local minimality.
- Any two-point configuration near BCC has its lattice near one of the 2³ − 1 = 7 index-2 sublattices. The classes are
  k0 ∈ ½Λ*/Λ*: one H class (simple cubic) and six N classes. I checked that these are distinct and complete.

**"Locally optimal".** E(θ) > E(BCC) for all chart points 0 < |θ| < r at each of the 7 representations. Equivalently, the
energy is a strict minimum modulo isometries in the configuration topology. A positive-definite Hessian at a critical
point gives this, since the energy is real-analytic in the chart near BCC.

## 2. Hessian certification

**Read-through of R1** (`r1_hessian.py`):
- The strain derivatives of exp(ε) x and of |exp(−ε)q|² are correct, including the SYM2 second-order term.
- The Hessian of f(|x|) is correct. The u–u reciprocal term −2πσ q qᵀ g is correct.
- The t–u reciprocal term is exactly 0, because sin(πℤ) = 0 and ∂φ/∂t = 0 at u = 0.
- The interval LDLᵀ with union-symmetrisation is a valid positive-definiteness certificate for every symmetric matrix in
  the enclosure.

**Tail bounds.** The counting bound #{x ∈ hℤ³ + c : |x| < ρ} ≤ (2ρ/h + 1)³ is valid. It also holds for translates,
which matters for k + Λ* in `kpoints_certify.py`. The shell summation is correct, and B(ρ) = 100ρ⁴e^{−πρ²} decreases for
ρ ≥ 1.2.

The inequality "every summand ≤ B(ρ)" is asserted but not derived anywhere (README.md:113, r1_hessian.py:76-77). I
bounded every summand type with explicit monotone majorants: Hessian real-space, reciprocal strain, u–u, and the D(k)
entries. On a 0.01 grid over [1.2, 20] the largest ratio to B is 0.226, so the claim holds with a factor of 4 to spare
(`redteam/tailclaims.py`).

**Independent recomputation (all 7 representations, not just 2).** `redteam/my_hessian.py` differs from R1 and R2 on
every axis:
- Ewald parameter α = 3/2 in erfc(αr)/r; the submission uses √π, 1.2 and 1.
- A different chart: volume-normalised linear strain A = (I+ε)·det(I+ε)^{−1/3}. At a critical point the Hessian does not
  depend on the chart when the charts agree to first order, so this also tests that the gradient is zero.
- A different Frobenius-orthonormal strain basis.
- No hand-derived second derivatives: arb Taylor jets (arb_series, forward-mode AD) along e_i and e_i + e_j, then
  polarisation.
- My own rigorous shell-by-shell tail bound for the jet coefficients, about 1.4e-23 per coefficient.
- A different certification: congruence by float eigenvectors, then Gershgorin (Sylvester's law of inertia) instead of
  LDLᵀ.

Results (`redteam/my_H.txt`, `redteam/my_N.txt`):

| Quantity | My value | Agreement with the submission |
|---|---|---|
| E(BCC) | −2.888461503053940127203 | identical |
| Gradient, t–u block | balls containing 0, ≤ 4e-23 | consistent |
| Strain eigenvalues | 0.1579017883855 (×2), 1.1784928091003 (×3) | all 7 representations |
| H-type H_uu | (2π/3)I | to 4e-23 |
| N-type H_uu eigenvalues | 0.1084741736366, 0.7560007602166, 5.4187103733264 | all six N |
| u-block entries vs R1's 30-digit strings | n/a | ≤ 2.6e-25 |
| Strain-block trace and trace of square vs R1 | n/a | ≤ 2e-24 |

- **Certified independently:** λ_min > 0.1579017883697 (H) and > 0.1084741736258 (N).
- **The exact claimed bounds:** an interval LDLᵀ of my enclosure minus the claimed μ succeeds, so λ_min > 0.1579017883853
  (H) and λ_min > 0.1084741736364 (N), as claimed (`redteam/cmp_claims.py`).

**The exact (2π/3)I block.** The argument is correct.
- For R ≠ 0, Δ[erfc(√π r)/r] = 4πe^{−π r²}, because it is minus the Laplacian of the potential of the screening
  Gaussian.
- Poisson summation then gives tr D(k) = 4π for k ∉ Λ*. I re-derived this, including the R = 0 bookkeeping.
- gH − H ∈ Λ* for every signed permutation g, and O_h acts irreducibly. So D(H) = (4π/3)I and the block is
  D(H)/2 = (2π/3)I.
- Numerically, my α = 3/2 code gives |H_uu − (2π/3)I| ≤ 4e-23.

**Strain block versus the literature.** Baiko, arXiv:1104.0173, Table 1 (opened) reports static bcc values
S1212 = 0.74240395 and A = 0.19894377, in units nZ²e²/(2a_l) with n·a_l³ = 2. In our units the scale factor is 2^{−4/3}:
- A × 2^{−4/3} = 0.0789508939 against λ_E/2 = 0.0789508942.
- S1212 × 2^{−4/3} = 0.2946232042 against λ_T/4 = 0.2946232023.

Both agree within the 8-digit rounding of the table. One nit: README.md:147 calls these "C₁₁ − C₁₂" and "C₄₄". Baiko's A
is the pre-stressed effective coefficient −P + S1111 − S1122, so the naming should follow Baiko.

## 3. Neighbourhood radius (`r1_radius.py`)

I checked each ingredient:
- ‖dⁿ/dsⁿ exp(A + sB)‖ ≤ ‖B‖ⁿ e^{‖A‖}, using the series expansion with k!/(k−n)! words.
- ‖B‖_op ≤ ‖B‖_F = |τ|.
- The Cauchy–Schwarz bounds on r′, φ′, φ″, φ‴. The constant 2/√3 is the maximum of 3τ²|v| on τ² + v² = 1.
- The radial third-derivative tensor: the exact cubic form is f‴c³ + (f″/ρ − f′/ρ²)(3c − 3c³), and their bound with 6(…)
  dominates it.
- f‴ = −6erfc/r⁴ − 12e/r³ − 8πe/r − 8π²r e, re-derived. Its bound uses lo for decreasing factors and hi for the r factor,
  which is correct.
- The derivatives of h(Q) = e^{−πQ}/Q up to third order.
- Leibniz and Faà di Bruno for (1 + cos φ)·h(Q(s)).
- The Taylor step: E(θ) − E(0) ≥ (μ/2)r² − (M3/6)r³ with a gradient that is exactly zero.
- The reduction of N2..N6 to N1 by O_h, which permutes |x|, coset membership and |q0|.

The "≤ 1e6 ρ⁶ e^{−0.9πρ²}" tail claim at r1_radius.py:67 also has no derivation. I evaluated their own per-term bounds
over ρ ∈ [9, 40] and the largest ratio is 2.5e-15, so it holds.

The bound is valid but crude. The actual third directional derivatives at θ = 0 in their exp chart (24 directions, jets)
are at most 5.8 (H) and 4.6 (N1), against M3 ≤ 1080 and 1099 (`redteam/m3check.py`). The radius 2.96e-4 could be about
100× larger. For comparison, Muratov–Novaga's FCC box for the Bravais problem has δ0 = 2e-4, which is the same order.

## 4. Extension to m ≤ 36

**Lemma 4** is correct and is standard Born–von Kármán lattice dynamics.
- At u = 0 every site of every strained BCC is an inversion centre, so ∂_u E ≡ 0 along the strain directions, and the
  t–u block vanishes.
- The displacement block is H_ij = (2/m²) Σ_{k∈L0*/Λ*} D(k) cos 2πk·(x_j0 − x_i0).
- The form is gauge-invariant under a uniform shift, so the condition u_1 = 0 leaves it positive definite exactly when
  D(k) > 0 for every k ≠ 0.

The submission checked this only at m = 3, with a cyclic quotient. I tested a **non-cyclic** case, m = 4 with
Λ/L0 = ℤ2 × ℤ2 (L0* = Λ* + {0, H, N1, N2}). I took the full 4-point energy (14-parameter chart, arb jets, α = 3/2) and
compared it with the Bloch prediction built from my own D(H), D(N1) and D(N2): max deviation 1.1e-16 (float comparison),
|H_tu| ≤ 4e-46, and the strain block is identical (`redteam/mpoint4.py`).

**Normalisation nit.** With ũ = (1/m) Σ u_j e^{−2πik·x_j0}, the form is **2** Σ ũ*Dũ. README.md:96 omits the 2, and
kpoints_certify.py:9 says "m|ũ|²_D". This does not affect positivity.

**The reduction to symmetry classes is valid.**
- D is Λ*-periodic, D(gk) = g D(k) gᵀ, and O_h is all 48 signed permutations.
- Every k ∈ L0*/Λ* has order dividing m, so k ∈ (1/m)Λ*.
- The irreducible wedge {k_x ≥ k_y ≥ k_z ≥ 0, k_x + k_y ≤ ½} is the correct one for the bcc Brillouin zone in these units.

**The set of 11,223 classes is complete.** By brute force I enumerated **all** elements of (1/n)Λ*/Λ* for every
2 ≤ n ≤ 36, not just the wedge. I mapped each to a complete invariant of its O_h ⋉ Λ* orbit (minimum over Λ* translates of
(|k|², sorted |components|)) and counted:
- 11,223 distinct nonzero orbits, exactly the submission's number;
- the submission's 11,223 points hit every orbit once: 0 missing, 0 extra, 0 duplicates;
- all JSON entries have `pd_certified` true and a positive `lambda_min_lower` (`redteam/kclasses.py`,
  `redteam/kclasses_output.txt`).

**D(k) values.** My own float64 code (α = 1.5, a different summation) matches the stored eigenvalues on 354 classes (all
m ≤ 6, the 25 smallest, 300 random) to 1.6e-14, with tr D = 4π to 2e-14 (`redteam/dk_spot.py`). The k-point certificate's
tail (shifted-lattice counting, 2·tail for k + Λ* and C0) is correct, and the summand bound holds (see §2).

**The zero-wavevector region.** The claim is stated only for m ≤ 36 (README.md:28-31, 33-35; issue_draft.md:4, 19).
- For finite m the nonzero k are discrete and |k| ≥ |(1,1,0)|/(2m) in integer units. The worst case is
  k = (1/72, 1/72, 0) with λ_min = 0.0015122, still 10²² times the entry error of 8e-26. No neighbourhood of Γ is
  involved.
- The package says correctly that "all m" needs a Γ-neighbourhood bound and does not claim it.

## 5. Novelty

**Key question: does the known positive-definite phonon spectrum of the bcc Coulomb crystal already imply this result?**
**Yes, at the level of physics numerics, and in a stronger form (every m, not only m ≤ 36).**

By Lemma 4, which is textbook harmonic lattice dynamics, the following are equivalent:
- (shear block > 0) and (D(k) > 0 for all k ∈ (1/m)Λ*\Λ*);
- the Hessian is positive definite in the m-point class.

So "shear constants positive" plus "D(k) ≻ 0 on the Brillouin zone minus Γ" gives strict local minimality for every m.
For m = 2 only three numbers are involved: λ_E and λ_T (the static shear constants, Fuchs 1936 as reported by Baiko 2011
Table 1) and λ_min D(N). D(H) is exact by symmetry. All three are classical.

The positivity of the bcc one-component-plasma phonon spectrum is long established numerically:
- Baiko–Potekhin–Yakovlev (arXiv:physics/0109018, opened) compute bcc, fcc and hcp phonon spectra over the Brillouin zone
  and tabulate ⟨(ω/ω_p)^{−2}⟩ = 12.972 and ⟨ln(ω/ω_p)⟩ = −0.831298 for bcc (Table I).
- Those values presuppose ω² > 0 essentially everywhere, though finite moments cannot rule out isolated zeros.
- That paper's references go back to Coldwell-Horsfall–Maradudin (1960), which I did not open.

None of this is a rigorous or interval certificate.

The rigorous mathematics literature I opened does not contain the result:
- **Muratov–Novaga** (arXiv:2610.29732, Sec. 7) prove only the Bravais global result and pose the two-point and m-point
  comparisons as open.
- **Bétermin** (arXiv:1611.07798, abstract) works among Bravais lattices only, and not with the Coulomb jellium energy.
- **Coulangeon–Schürmann 2012** (arXiv:1005.4373, opened) prove local optimality among all periodic sets only for lattices
  whose shells are 4-designs, and only for p_s with s > d/2 or Gaussians with large c. Their Thm 4.4(2) and Cor. 4.5 cover
  D4, E8 and Leech. BCC shells are O_h-orbits: the first shell, the cube vertices, has E[x⁴] = 1/9 ≠ 1/5, so it is not a
  4-design. Thm 4.4(1) does give criticality of BCC among periodic sets for completely monotone potentials, the analogue of
  the criticality part of Lemmas 1 and 4.
- **Coulangeon–Schürmann 2018** (arXiv:1802.02072, opened) compute 2-periodic Hessians in the Gaussian core model, the
  same method as here. They mention only numerically that bcc appears optimal in 3D for small c. Nothing for the Coulomb
  energy.
- **Tracker:** a search for "1614" returns only #399 (Problem 69, sliding square layers, a different restricted family).
  Searches for "jellium", "Coulomb crystal", "phonon" and "Wigner crystal" return nothing on PC-1614.

**Assessment.** The result is correct but low in novelty. It is the first certified (interval-arithmetic) statement I
found of a fact physicists have treated as known for decades.

Its value by the catalog's standard is modest:
- The catalog problem is the global comparison; the checker's scope is a counterexample search.
- A local certificate does not move the open question, but it is a legitimate partial result.
- The most reusable piece is the explicit two-point neighbourhood. A Muratov–Novaga-style global proof needs a quantified
  exclusion ball around the reference.

The m ≤ 36 extension adds certification of finitely many classical phonon values. The genuinely missing step for all m is
the certified small-k analysis, which the package honestly says it did not do.

## Issues to fix (none block soundness)

1. **Novelty framing** (README.md:7-31, 145-147, 178-179; issue_draft.md:4, 11; log.md:43). Say explicitly that, through
   Lemma 4, the claim is the interval-certified form of the classical dynamical stability of the bcc OCP lattice
   (positive phonon spectrum plus Fuchs shear constants), which numerically gives the statement for every m. Present the
   contribution as rigour plus an explicit neighbourhood. "No source found that certifies…" is true, but it needs that
   sentence beside it.
2. **Missing derivations for the tail-summand inequalities** that the rigour rests on: README.md:113, r1_hessian.py:76-77,
   r1_radius.py:67 and the identical form in kpoints_certify.py:66-71. Add the short majorant argument; §2 and §3 above
   give one.
3. **Cite and distinguish Coulangeon–Schürmann (2012, 2018).** They are the closest rigorous prior work on local
   optimality among periodic sets: the 4-design condition fails for BCC, and the exponent and potential classes differ.
4. **Citation hygiene.** issue_draft.md:4 says "Fuchs/Baiko's"; write "Baiko 2011 Table 1, which reports agreement with
   Fuchs 1936", since Fuchs was not opened. README.md:147 should use Baiko's pre-stressed coefficient names (A, S1212)
   instead of C₁₁ − C₁₂ and C₄₄.
5. **Misquote.** issue_draft.md:6 quotes the final lines as "all 11223 classes certified positive definite". That string
   is not in check_output.txt, which prints three per-range lines (3450, 3871, 3902), and the file actually ends with the
   m = 3 check.
6. **Normalisation of the Bloch form** (README.md:96, kpoints_certify.py:9). The factor should be 2, not 1 or m. This is
   harmless.
7. **Optional.** The radius could be raised by about 100× with a sharper M3, since the actual values are about 6 against
   the bound of about 1100.
