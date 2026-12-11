> Independent Claude referee report on an earlier draft of this package, given only the package. Its four required fixes (listed at the end) were all applied before publication; see `../log.md`. Kept verbatim except for the last line, where a local scratch path was removed.

# PC-6139: adversarial referee report (Claude, 2026-12-10)

Package: `claude-submissions/PC-6139/` (not modified). Nothing posted anywhere. No Codex/GPT used.
Load: one core at `nice 10`; one B&B slab re-run (45 s), plus small direct-sum scripts.

## Verdicts

| Claim | Verdict |
|---|---|
| (A) Theorem A, s ∈ [5.2, 14.5], and Corollary B for 5.2 ≤ b < a ≤ 14.5 | **SOUND** (only minor nits; no gap that affects the result found) |
| (B) Conjecture 1.3 is false (counterexamples at s = 14.9..30; A₂ a strict local max at s = 16, 18, 20, 30) | **SOUND, but NOT NOVEL**: published on 2026-11-27 by Dajun Sun (GitHub + Zenodo), with more than the package shows. The package must cite it and drop any priority claim. |

---

## 1. Is the package's F_s the one in the conjecture? Yes.

I checked this against the text of arXiv:2104.09795v3, which I downloaded and read:
- **Conjecture 1.3 (p. 4):** "For all s > 2, A₂ is the unique minimizer, among the two-dimensional lattices of unit density, of F_s(L) := −Σ' (s log|p| + 1)/|p|^s."
- **Normalization:** L₂(1) means co-volume |det(u,v)| = 1 (Def. 2.1), |p| is the Euclidean norm, ζ_L(s) = Σ'|p|^{-s} (eq. 1.3), and A₂ has side √(2/√3) (eq. 1.4).
- **The package's form matches:** q = |p|² = |mz+n|²/y (Prop. 2.1 parametrization) and F = Σ' −(σ log q + 1) q^{-σ} with s = 2σ. The s-range is the same: all s > 2, with no restriction.
- **The conjecture is stated literally.** The disproof is therefore of the conjecture as written. It does not rest on a different normalization.
- **Large-s failure is almost forced.** Bétermin himself remarks that r ↦ −(s log r + 1) r^{-s} is a one-well potential with minimum −1 at r = 1. The square lattice has 4 points at r = 1, so F_s(Z²) ≤ −4. Every point of A₂ has r > 1, so F_s(A₂) → 0. This settles very large s in one line; the package's certificates fix the threshold near 14.9.

**Reduction to the free-scale problem (§3.1 of the paper):**
- Bétermin uses the criterion Q_{α,β}(L) > α/β for all L ≠ A₂. This gives V_{α,β} ≥ 1: A₂ is optimal at every fixed co-volume V ≤ 1. Together with the volume bound (2.5) of Thm 2.6, it gives free-scale optimality.
- The criterion is **sufficient only**. PROOF.md:32 says "A₂ is the free-scale minimizer **iff** Q_{a,b} > a/b". That is wrong as stated. It should say "if" (equivalently, "iff V_{a,b} ≥ 1").
- The package only uses the "if" direction, so the corollary is not affected.
- g_L(s) = (ζ_L − ζ_{A₂})/s and s² g_L′ = F_s(L) − F_s(A₂) are correct. The PC-6139 energy ζ₂(S,a)/a − ζ₂(S,b)/b has c₁ = 1/a > 0 and c₂ = 1/b > 0, so the reduction applies. I checked this against the problem statement in commons_founding.json.

**A consequence to state carefully:** the failure of Conj. 1.3 does **not** refute triangular free-scale optimality for large exponents, because Q is only sufficient. The package words this correctly ("the monotonicity route stops"). Sun's Theorem 4 goes further: the Q criterion itself fails, for example at (32,6) and (44,6).

## 2. Independent numerics (my own code: plain direct sums, double precision with fsum, N = 40 and N = 60)

| s | shape z | F_s(z) − F_s(A₂), mine | Package |
|---|---|---|---|
| 14.9 | 0.3531 + 0.935586i | −5.56621e-4 | −5.56621e-4 |
| 15 | 0.3383 + 0.941038i | −5.631798e-3 | −5.631798e-3 |
| 16 | 0.26 + 0.965609i | −0.082349166 | −0.082349164 |
| 20 | 0.12 + 0.992774i | −0.56703667 | −0.56703667 |
| 16 / 20 / 30 | square | −0.0167133 / −0.5588298 / −1.81126 | same |
| 14.5 | 0.3531 + 0.935586i | +0.0179 (positive, as Theorem A requires) | — |

- **Hessian at ρ** (finite differences, h = 1e-3): s = 14: +9.558·I; s = 15.8: +0.484·I; s = 16: **−0.665·I**; s = 18: −13.425·I. This matches the package, so A₂ is a strict local maximum at s = 16.
- **Rhombic-arc scan:** the global minimum on |z| = 1 is still near ρ at s = 14.85 (the secondary branch is +1.7e-3). It turns negative at s = 14.9. The first failure is between 14.85 and 14.9, consistent with Sun's 14.888.
- **Ewald centre values against my direct sums** (cert4.center_full vs my code, 10 points with s ∈ [5.2, 14.5]): agreement is 1e-13 to 1e-10 for s ≥ 7. At s ≈ 5.2–5.5 the gap is up to 7.6e-7, which is exactly the size of my direct sum's truncation error there. A phi_box enclosure contained 3 random direct-sum values.

## 3. Branch-and-bound audit for (A)

I read bnb.py, local.py, largey.py, cert4.py, cert3.py, cert2.py and lat.py, and checked them as follows.

**Coverage:**
- The grid is [0, ½] × [0.8125, 2] in dyadic boxes, so edges and squares are exact in double. Since √3/2 > 0.8125, the region y ≥ √3/2 is covered.
- Boxes are skipped only when the far corner has x² + y² < 1, which is correct.
- Boxes are skipped as "local" only when they lie wholly inside ρ ± r.
- Boxes that straddle |z| = 1 are evaluated on the whole box, which is conservative. No point outside D near ρ is equivalent to ρ except ρ itself.
- σ-slabs are contiguous over [2.6, 7.25] in both the main run and the replay (verify_runs.py re-run: True/True).
- I re-ran slab σ ∈ [7.2, 7.25] from scratch: ok, 282 boxes, min_lb 2.5e-5, local r = 0.005 passes (μ = 6.95, M = 1980). I could not run r = 0.01 there (3μ/M = 0.0066), as expected.

**Region y ≥ 2 (largey.py):** I re-derived the bound myself.
- The m = 0 row formula 2y^σ[(σ log y − 1)ζ(2σ) + 2σζ′(2σ)] is exact.
- For the m ≠ 0 rows, (σL + 1) q^{-1/2} ≤ 2σ/e + 1, combined with "Σ_n f(n + c) ≤ max f + ∫ f" and ∫(t²/y + m²y)^{-γ} dt = B m^{2−2σ} y^{1−γ}, gives exactly the stated err.
- The monotonicity condition log y + 2ζ′/ζ > 0 is checked at Y = 2 and only improves as y grows; err decreases in y.
- Sound.

**Third derivatives (cert4.third_direct):**
- G-derivatives of −(σL + 1)e^{−σL}: all 9 checked by hand, correct.
- q-derivatives through third order: correct.
- d³ log q, the Faà di Bruno assembly and the multinomial MULT weights: correct.
- Tail chain bounds |L_i| ≤ 2/y, |L_ij| ≤ 6/y², |L_ijk| ≤ 34/y³ hold, and are conservative (in fact |q_x|, |q_y| ≤ q/y).
- The polynomial-in-L bounds feeding t0..t3 match the formulas.
- Counting bound N(t) ≤ (2√t/r₁ + 1)² (disjoint discs): correct. r₁ is taken from the minimum q over the box. The shortest vector (0,1) has q = 1/y ≤ 1.23, so it is always enumerated.
- Stieltjes tail Σ_{q>q₀} L^k q^{-σ} ≤ κ(σ + k)J_k needs L ≥ 1 and h decreasing; both hold for q₀ = 60.
- Points enumerated but with q > Q₀ at some point of the box are counted exactly, and the tail bound still dominates the true remainder. OK.
- The σσσ term of F(ρ) is subtracted (cert4.py:184). The mixed terms do not involve ρ. OK.

**Ewald tails:**
- The `gamma_upper` argument order is consistent with its use (I verified Γ(1, 2) = e^{-2}).
- The quadrature tail ∫_T^∞ t^N e^{-λt} = Γ(N+1, λT)/λ^{N+1}: correct.
- `tail_bound_pow`'s Fubini step: I checked numerically with Arb (L₀ = 38, 44; K = 7..13; ν = 1..4). Wherever my check resolved, the bound exceeded the exact value by about 2–5×. Either way these terms are about 1e-13, against box margins of 1e-5.
- tail_mag's coefficient constant C dominates the f, f_s and f_ss coefficient sums. Its λ-derivative chain factors are conservative.

**Taylor model (cert4.phi_box):**
- h enters as symmetric balls [−h, h], and the squared terms as [0, h²].
- The cross terms carry the correct factor.
- The remainder is (1/6) Σ MULT·|D3(box)|·h_i h_j h_k.
- This is a valid enclosure.

**Local argument (local.py):**
- Φ(ρ, σ) = 0 and ∇_{xy}Φ(ρ, σ) = 0 by the order-3 stabilizer.
- H(ρ, σ) over the slab is H(ρ, σ_c) + D3_{··σ}(N × slab)·(σ − σ_c), by the mean value theorem.
- The Gershgorin bound μ gives hᵀHh ≥ μ|h|₂² ≥ μ|h|∞².
- The remainder is bounded by (M/6)|h|∞³.
- So Φ > 0 on N∖{ρ} whenever r < 3μ/M. This proves uniqueness near ρ correctly.

**Nits (none changes the result):**
1. **local.py:10,14** expands about the float ρ_y = 0.8660254037844386, not about the exact √3/2. The true gradient at the float point is about 1e-16·M, roughly 1e-13. That is not rigorously carried, but it is far below μ ≈ 3–7, and the local square still contains the true ρ. It costs one line to fix: pass arb ρ, or add an M·ε term.
2. **PROOF.md:32** "iff" should be "if" (see §1).
3. **Unverified range.** The combined range "2 < b < a ≤ 14.5" (PROOF.md:16) relies on Bétermin's ref. [2, Thm 1.2.B.2], which the package says it did not open. Only 5.2 ≤ b < a ≤ 14.5 is self-contained; the package already says so.
4. **Trusted tools.** Rigor rests on python-flint 0.6.0 (Arb) and acb.integral. That is standard but should be named as a trusted base.

## 4. Novelty

**(B) is already public, and the package does not cite it.**

Dajun Sun (Yangzhou Univ.), "Disproof of Bétermin's Conjecture on the 2D Epstein Zeta Derivative Functional": https://github.com/moyu474/betermin-conjecture-disproof, Zenodo DOI 10.5281/zenodo.24585656. The repository was created 2026-11-27 (UTC), about two weeks before this package. Its README claims:
- **Analytic local disproof:** Hess F_s(ρ) = (2/3)Δ_H F_s(A₂)·I, negative for all s > 2 + 4/ln(4/3) ≈ 15.904. The certified sign-change point is s_loc ≈ 15.884730.
- **Analytic global disproof via Z²** for all s ≥ 16; the certified crossing is s_{Z²} ≈ 15.869479.
- **An interval-certified witness at s = 15:** F₁₅(rhombic 70.2238°) − F₁₅(A₂) < −0.005631. This is the same value as the package's s = 15 entry (−0.005631798).
- **A numerical first crossing** on the rhombic arc at s ≈ 14.888.
- **Failure of the Q criterion** at (32,6), (44,6), (22,11), (24,12) and (17,15), plus a hard-disk bound V_{γβ,β} → ≤ √3/2.

So Theorem C is a re-derivation of published (though self-published, not peer-reviewed) work.
- The package should cite Sun and present its counterexamples only as an independent confirmation.
- issue_draft.md must not call the disproof new.
- The README "Also: Conjecture 1.3 is **false**" (README.md:11) and PROOF.md:19 must be reworded and attributed.

**(A) and Corollary B: no prior proof found.**
- Bétermin (2104.09795) proves (12,6) and (k,6) for k = 14..24 with a floating-point grid, and nothing for general real pairs.
- Luo–Wei 2212.10727 fully classify (12,6) at fixed area for every b. They only *remark* (Remark 1.3) that their method "can be easily adopted" to general (s₁, s₂). That is not a theorem, but it should be cited as a competing claim of method.
- I found no 2024–2026 paper proving free-scale triangular optimality for a continuum of real pairs.
- Sun's repo is about the failure of Conj. 1.3 above about 14.9. It does not certify Conj. 1.3 on [5.2, 14.5], so as far as I found, Theorem A (certified positivity on the whole interval) is new.

## 5. Required changes before any posting

1. Cite Sun (GitHub/Zenodo, 2026-11-27) for the disproof. Reframe Theorem C as an independent check; remove the priority claim in README/issue_draft.
2. PROOF.md:32: change "iff" to "if" (Bétermin's Q criterion is sufficient: Q > a/b gives V_{a,b} ≥ 1).
3. local.py: expand about exact arb ρ, or carry the float offset.
4. Mention Luo–Wei Remark 1.3 (general exponents claimed "easily adopted", not proved).

Sources: arXiv:2104.09795v3 (read in full where relevant), arXiv:2212.10727 (abstract, §1),
https://github.com/moyu474/betermin-conjecture-disproof (README), commons_founding.json entry PC-006139.
My own scripts: kept in a local scratch folder; their text and output are in `../trace/PC-6139.jsonl`, session `referee`.
