# PC-2119: entanglement-breaking Pauli channels and stabilizer-dephasing decompositions

**Claim type: partial result.** This note does not prove Conjecture 4 of Kitzinger, Eisert and Kunjwal (arXiv:2611.34872) for n ≥ 3. It proves two structural facts:

- **Theorem A (n = 2).** The two-qubit entanglement-breaking (EB) Pauli channels are exactly the convex mixtures of Pauli-corrected stabilizer-basis dephasings: EB₂ = L₂. Equivalently, a two-ququart lattice Bell-diagonal state is separable exactly when it is a mixture of the 60 dephasing (Choi) states (§4). This gives a short, input-independent proof of Conjecture 4 at n = 2.
- **Theorem B (n ≥ 3).** For every n ≥ 3 there is an EB Pauli channel outside L_n, and even outside the larger polytope K_n defined below. An explicit three-qubit example comes with an exact rational certificate.

Consequently the property "every EB Pauli channel is measure-and-prepare with stabilizer preparations" holds exactly for n ≤ 2, and the threshold n = 3 is sharp. Hence for n ≥ 3 no input-independent "stabilizer-preparation" decomposition, i.e. a certificate λ ∈ K_n (stabilizer-dephasing mixtures plus the Pauli-ℓ1 points e_I ± e_Q), can prove Conjecture 4. Theorem B does not rule out input-independent decompositions into other magic-breaking Pauli channels outside K_n.

## 1. Notation

- **Pauli strings.** 𝒫_n is the set of 4ⁿ Hermitian Pauli strings. ε(P,Q) = ±1 is the commutation sign, and θ_Q = (−1)^{#Y(Q)}.
- **Pauli vector of a state.** x_Q(ρ) = Tr(ρQ), so x_I = 1. STAB_n is the convex hull of the Pauli vectors of the pure stabilizer states (6, 60 and 1080 of them for n = 1, 2, 3).
- **Pauli channels.** A Pauli channel acts as N_λ(Q) = λ_Q Q with λ_I = 1. Its error probabilities are p_P = 4⁻ⁿ Σ_Q ε(P,Q) λ_Q, and complete positivity means p ≥ 0. A channel is PPT iff in addition q_P = 4⁻ⁿ Σ_Q ε(P,Q) θ_Q λ_Q ≥ 0 (KEK Prop. 1, re-derived numerically in `ppt2_in_L2.py`).
- **The four channel sets.** Each is a subset of ℝ^{𝒫_n}:
  - EB_n: the λ of EB Pauli channels.
  - L_n = conv{ χ·1_S }, where S runs over the Lagrangian label groups (the stabilizer groups, as sets of Pauli labels) and χ over the characters of S. These are exactly the λ of the channels P ∘ D_S, with D_S(ρ) = 2⁻ⁿ Σ_{g∈S} gρg. For n = 1, 2, 3 there are 6, 60 and 1080 vertices.
  - K_n = conv( L_n ∪ { e_I ± e_Q : Q ≠ I } ).
  - M_n = { λ : N_λ(D_n) ⊆ STAB_n }, the magic-breaking Pauli channels.
- **Conjecture 4** is the statement EB_n ⊆ M_n.

## 2. Reformulation (Lemma 1)

EB_n = conv{ a∘b : a, b Pauli vectors of pure states }, and the output N_λ(ρ) has Pauli vector λ∘x(ρ). Hence Conjecture 4 holds iff a∘b∘c ∈ STAB_n for all pure states a, b, c.

*Proof.*
- **(⊆)** An EB channel is measure-and-prepare: E(ρ) = Σ_k Tr(M_kρ) ω_k (Horodecki–Shor–Ruskai). For a Pauli channel, λ_Q = 2⁻ⁿ Tr(Q E(Q)) = Σ_k μ_k t_{k,Q} w_{k,Q}, where:
  - μ_k = Tr M_k / 2ⁿ, and these weights sum to 1;
  - t_k = x(M_k / Tr M_k);
  - w_k = x(ω_k).

  Mixed states then split into pure ones by bilinearity.
- **(⊇)** For states τ, σ, the channel ρ ↦ 2⁻ⁿ Σ_P Tr(PτPρ) PσP is measure-and-prepare with POVM {2⁻ⁿ PτP}, so it is EB. Its eigenvalues are λ = x(τ)∘x(σ).

This "triple Schur product" form already appears in Eriksson's preprint (airr ARR-2026-5653A5SAM19S2T7V, §6). A further form, not used below: a∘b∘c is the Pauli vector of Φ^{⊗n}(ρ₁⊗ρ₂⊗ρ₃ᵀ), where Φ is the decoder of the 3-qubit bit-flip code (syndrome measurement and correction), with Φ*(X, Y, Z) = (XXX, −YYY, ZZZ). Both forms are checked numerically in `r2_reformulation.py` to 4e-16.

## 3. Equivalent descriptions of L_n (Lemma 2)

For a Pauli channel λ the following are equivalent:
- (i) λ ∈ L_n;
- (ii) N_λ is a convex mixture of the channels P∘D_S;
- (iii) N_λ has a measure-and-prepare form whose preparations all lie in STAB_n;
- (iv) λ ∈ conv{ a∘s : a a state, s a pure stabilizer state }.

Moreover L_n ⊆ K_n ⊆ M_n.

*Proof.*
- **(i)⇔(ii)** holds by the definition of L_n.
- **(iii)⇒(iv)**:
  - First write each preparation as a mixture of pure stabilizer states, absorbing the weights into the POVM.
  - Then take the Pauli twirl as in Lemma 1. It leaves a Pauli channel unchanged.
- **(iv)⇒(i)**:
  - a∘s is supported on the group S of s. Its Fourier coefficients over the characters of S are w_χ = Tr(ρ_a Π_{χs}) ≥ 0. Here Π_{χs} is the projector onto the stabilizer state with sign pattern χ·s.
  - So a∘s = Σ_χ w_χ χ·1_S.
- **(ii)⇒(iii)** holds because D_S is measure-and-prepare in the stabilizer basis of S.
- **L_n ⊆ M_n** holds because P D_S(ρ) P is a mixture of stabilizer states.
- **The points e_I ± e_Q lie in M_n**: (e_I ± e_Q)∘x = e_I ± x_Q e_Q is a convex combination of e_I ± e_Q, and e_I ± e_Q is the Pauli vector of (I ± Q)/2ⁿ ∈ STAB_n.
- **K_n ⊆ M_n** then follows by convexity. ∎

## 4. Theorem A: EB₂ = L₂

L₂ ⊆ EB₂ is clear: each vertex is s∘t with s, t stabilizer states, which is EB by Lemma 1.

For EB₂ ⊆ L₂: L₂ is a full-dimensional polytope in ℝ¹⁵ with 60 vertices. cddlib in exact GMP arithmetic gives **1280 facets** g·λ ≤ h. Every facet holds on EB₂, by one of two certificates.

1. **32 facets are CP/PPT rows.** For these, h − g·λ equals h·4ⁿ p_P(λ) or h·4ⁿ q_P(λ) for some P, so it is ≥ 0 on PPT₂ ⊇ EB₂.
2. **1248 facets are Sym² facets.** For these the 10×10 rational matrix h·1 − Σ_Q |g_Q| Q⊗Q is PSD on Sym²(ℂ⁴). This is checked by an exact FLINT characteristic polynomial and a Descartes sign test. For pure states α, β it gives

   g·(a∘b) ≤ ½ Σ_Q |g_Q| (a_Q² + b_Q²) = ½ (⟨α⊗α|M|α⊗α⟩ + ⟨β⊗β|M|β⊗β⟩) ≤ h,

   because ⟨α|Q|α⟩² = ⟨α⊗α|Q⊗Q|α⊗α⟩ and α⊗α ∈ Sym².

By Lemma 1, EB₂ is the convex hull of the pure products, so every facet holds on EB₂. ∎

**Equivalent form: lattice Bell-diagonal states.** The Choi state of a two-qubit Pauli channel is the two-ququart (ℂ⁴⊗ℂ⁴) state J = Σ_P p_P |Φ_P⟩⟨Φ_P| with |Φ_P⟩ = (P⊗1)|Φ⁺⟩, i.e. a lattice Bell-diagonal state, and every such state arises this way. The channel is EB iff J is separable. The Choi state of P∘D_S is the uniform mixture of the four |Φ_{PQ}⟩, Q ∈ S: a rank-4 state supported on a coset of a Lagrangian subgroup of 𝔽₂⁴ (15 Lagrangians × 4 cosets = 60 states). Theorem A is therefore equivalent to:

> *A two-ququart lattice Bell-diagonal state is separable if and only if it is a convex mixture of the 60 dephasing (Choi) states.*

Relation to the lattice-state literature:
- These 60 states are the 15 + 45 "special quadruples" of Benatti–Karbalaii (arXiv:1301.3442) and the 60 "affine Lagrangian-plane states" of Patra–Hiesmayr (arXiv:2610.12000, Lemma 1).
- Known results give the inner direction and sufficient or necessary conditions only:
  - the 60 states (hence their hull) are separable (Patra–Hiesmayr Lemma 1);
  - Benatti–Floreanini–Liguori (arXiv:0803.1778) prove separability of PPT lattice states via decompositions into rank-4 states;
  - Benatti–Karbalaii prove separability from uniform coverings and entanglement when a point lies in no contained quadruple (their Thm 2), and leave a conjecture open;
  - Patra–Hiesmayr show that the PermPPT region lies inside the hull (their Table IV).
- As far as we found, none of them states the outer inclusion SEP ⊆ hull of the 60, which is the new content of Theorem A.
- Nathanson–Ruskai (quant-ph/0611106, Thm 7) give an exact EB region for Pauli diagonal channels constant on axes. On the 2-parameter slice λ = u on the three Paulis of one Lagrangian and v on the other twelve, their region and the slice of L₂ have the same four vertices (−1/3, 0), (0, 1/4), (1/3, −1/6), (1, 0), in agreement with Theorem A (exact cdd check by the referee).

- **Symmetry.** Under (unsigned Clifford permutations) × (Pauli sign flips), the 1280 facets form 4 orbits of sizes 16 (CP rows), 16 (PPT rows), 96 and 1152.
  - The 96-orbit has pairwise anticommuting supports of size 5, for example {IY, IZ, XX, YX, ZX}.
  - The 1152-orbit has 10-term supports with bound 2.
  - The certification does not use the symmetry: all 1280 facets are checked one by one.
- **The quadratic bound is essential.** PPT₂ has 252 vertices (cf. Eriksson A, Theorem 2), and 192 of them lie outside L₂ (exact). The exact LP maximum of a 1152-orbit facet is:
  - 10/3 over PPT₂;
  - 8/3 over PPT₂ ∩ {Σ|λ_Q| ≤ 3}, Eriksson's ℓ1 ceiling for EB_n;
  - 5/2 over PPT₂ ∩ C₂, where C_n = {Σ_{Q∈A} |λ_Q| ≤ 1 for every anticommuting set A}, both with and without the ℓ1 ceiling.

  So Theorem A does not follow from PPT plus these linear EB inequalities.
- **Corollary (Conjecture 4 for n = 2, already known).** Every two-qubit EB Pauli channel is a mixture of stabilizer dephasings followed by Paulis. Its output is therefore a stabilizer mixture for every input. Earlier proofs of B₂ = STAB₂ (KEK Theorem 2(vi), Eriksson A, Jung) check the 22,320 facets of STAB₂ against the extreme points of PPT₂; this proof avoids that check. KEK's own n = 2 result is a numerical verification, as the paper says ("an exact conceptual proof of this equality remains to be given"); Eriksson A and Jung give exact proofs.

## 5. Theorem B: EB_n ⊄ K_n for every n ≥ 3

**n = 3** (`cert_n3.json`, verified by `exact_n3.py verify`):
- **The channel.** α and β are explicit 3-qubit vectors with Gaussian-rational amplitudes, and λ = a∘b. This λ is EB by Lemma 1. Its physical realisation is checked numerically in `r2_redteam.py` to 6e-16.
- **The witness.** h is an integer vector with entries in {±1, ±3, ±5} on all 63 non-identity Paulis.
- **Exact checks:**
  - Σ_Q h_Q v_Q ≤ 7 for all 1080 vertices v of L₃, with 225 tight. The exact rank of [1 v] is 64 over all 1080 vertices and 63 on the 225 tight ones (rank ≤ 63 is automatic there, because the hyperplane misses the origin), so the witness defines a **facet** of the full-dimensional polytope L₃ (`n3_facet_rank.py`).
  - |h_Q| ≤ 5 < 7, so the inequality also holds at the points e_I ± e_Q.
  - Σ_Q h_Q λ_Q = 7 · 8603969609127/7003262366471 ≈ 8.59996 > 7.

  So λ ∉ K₃ ⊇ L₃. Numerically, the maximum of this witness over EB₃ is 8.6 = 43/5, and the largest K₃- and L₃-gauge found over EB₃ is 43/35.

**n > 3 (restriction lemma).** Let λ ∈ EB_n \ K_n, and set λ' = λ ⊗ (1, 0, 0, 1), the λ of N_λ ⊗ Δ_Z, which is EB.
- Suppose λ' = Σ μ_k v_k with v_k vertices of K_{n+1}.
- Restrict to the coordinates Q⊗I:
  - A character on a Lagrangian S′ restricts to a character χ on the isotropic group T = {Q : Q⊗I ∈ S′}, extended by 0 elsewhere.
  - That restriction equals the average of the characters of any Lagrangian S ⊇ T that extend χ, so it lies in L_n.
  - The points e_I ± e_{Q⊗R} restrict either to e_I ± e_Q (when R = I) or to e_I.
- Hence λ ∈ K_n, a contradiction. ∎

**Interpretation.** For n ≥ 3 some EB Pauli channels have no measure-and-prepare realisation with stabilizer (mixed) preparations, even after adding any amount of the Pauli-ℓ1 "free noise" e_I ± e_Q. Every input-independent certificate of the form "λ ∈ K_n" (stabilizer-dephasing mixtures plus the points e_I ± e_Q; in particular "λ ∈ L_n") therefore fails for every n ≥ 3. This does not exclude input-independent decompositions into other magic-breaking Pauli channels outside K_n: numerically the obstruction channel itself lies in M₃ \ K₃ (§6). Issue #423 found an obstruction of this kind at n = 6 within a cubic-phase family; by Theorem A the general threshold is n = 3.

## 6. What is not proved, and numerical status

- **Conjecture 4 for n ≥ 3 remains open here.**
- **Adversarial search at n = 3.** The method is: an LP membership test in STAB₃ (1080 vertices), dual witnesses, and eigenvector seesaw over (a, b, c). Over more than 330 restarts the maximum stabilizer gauge of a∘b∘c is exactly 1.0000000000. It is reached at stabilizer configurations and never exceeded.
- **The obstruction channel of Theorem B** still maps every tested input to gauge ≤ 0.74, comfortably inside STAB₃.
- **Method limits found:**
  - The tripartite PPT relaxation of max Tr[(Σ_Q f_Q Q⊗Q⊗Q) ρ₁⊗ρ₂⊗ρ₃] is not tight even at n = 1. For f = (1,1,1) it gives √3, attained by the fully-PPT entangled state (I + (XXX+YYY+ZZZ)/√3)/8.
  - Full facet enumeration of STAB₃ is reported intractable (A. B. P. Junior et al., arXiv:2504.12518).
  - So facet-by-facet SDP certificates do not reach n = 3 with the tools used here.
