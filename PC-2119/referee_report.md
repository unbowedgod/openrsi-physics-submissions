# PC-2119: adversarial referee report

> Copy of the referee report, filed after the review. Local paths were removed. File:line references point to the package *before* the fixes; the log.md entry dated 2026-12-11 lists the changes.

Referee: Claude Code (Claude Opus 5.5), review sub-agent, 2026-12-11.
Package: this package, before the fixes (read-only during the review; not modified). All 34 SHA256SUMS entries verify.
My scripts and outputs are in my local `redteam/` workspace, which is not part of this package. The facet-rank check is included, adapted, as `submission/n3_facet_rank.py`.

## Verdict: SOUND (with wording and citation fixes)

Both theorems survive independent re-derivation and independent exact re-computation:

- **Theorem A (EB₂ = L₂).** The argument is valid. The 1280-facet list is complete, which I proved by an exact ridge-closure certificate. All 1280 facets hold on EB₂.
- **Theorem B (EB_n ⊄ K_n ⊇ L_n for n ≥ 3).** The certificate is exact and correct. The restriction lemma is valid, and I checked it directly at n = 4.

No mathematical gap was found. Four issues should be fixed before posting (ranked below). None of them affects the theorems.

## Findings, most serious first

1. **Overclaim in the interpretation** (`submission/proof.md:8`).
   - The text says: "Any proof of Conjecture 4 for n ≥ 3 must use decompositions that depend on the input state."
   - Theorem B only rules out certificates of the form λ ∈ K_n (stabilizer-dephasing mixtures plus the ℓ1 points e_I ± e_Q).
   - An input-independent proof could still decompose λ into other magic-breaking Pauli channels outside K_n. The obstruction channel itself is numerically in M₃ \ K₃.
   - Fix: say "…cannot be proved by decomposing the channel into stabilizer-preparation (K_n) channels". README.md:20, issue_draft.md:8 and log.md:81 already phrase it this way.
   - `proof.md:107` ("a polytope of magic-breaking channels built from stabilizer dephasings") should also name K_n explicitly.
2. **Wrong face dimension; the witness is in fact a FACET of L₃.** Affected lines: `submission/proof.md:93` ("a face of codimension 2"), `log.md:56`, `submission/n3_obstruction_numerics.py:17` and `check_output.txt:63` (criterion "64 = facet").
   - All tight points satisfy h·v = 7 on a hyperplane that misses the origin, so rank[1 v] ≤ 63 always. A facet of the full-dimensional 63-dim polytope therefore has rank[1 v] = 63, not 64.
   - My exact FLINT ranks: rank[1 v] = 64 over all 1080 vertices (L₃ is full-dimensional), and **63 on the 225 tight vertices**, so this is a facet (`redteam/rr_face.py`).
   - This is harmless; in fact it is stronger: the witness is an explicit facet of L₃. Correct the text.
3. **Missing related literature (novelty framing).** EB₂ = L₂ is equivalent to a complete separability criterion for 4⊗4 "lattice" Bell-diagonal states, i.e. the Choi states of 2-qubit Pauli channels: *separable ⇔ in the convex hull of the 60 affine-Lagrangian-plane ("special quadruple") states*. The package cites none of the following, all of which I opened:
   - **Benatti–Floreanini–Liguori**, arXiv:0803.1778. Separable PPT lattice states via decompositions into rank-4 states.
   - **Benatti–Karbalaii**, arXiv:1301.3442.
     - Defines the 15+45 "special quadruples".
     - Proves separability from uniform coverings.
     - Proves entanglement when a point lies in no contained quadruple (their Thm 2).
     - Leaves a conjecture open, with a rank-11 PPT example undecided.
   - **Patra–Hiesmayr**, arXiv:2610.12000 (Oct 2026).
     - Lemma 1 says the 60 "affine Lagrangian-plane states" are separable.
     - It proves that the PermPPT region lies inside their hull (Table IV).
     - It does **not** state that every separable state lies in that hull.
   - **Nathanson–Ruskai**, quant-ph/0611106. An exact EB characterization (their Thm 7) for one-symmetry-axis channels, which in d = 4 are 2-qubit Pauli channels.

   None of these states Theorem A's outer inclusion (SEP ⊆ hull of the 60). So Theorem A still looks new, and the lattice-state framing makes it stronger. Cite these papers and add the restatement.
4. **Minor points.**
   - KEK's own n = 2 result (Thm 2(vi)) is explicitly "numerical verification" (KEK text: "an exact conceptual proof of this equality remains to be given"). Eriksson A and Jung give the exact proofs. The package's attribution is fine; it could add this nuance.
   - I did not open Junior et al., arXiv:2504.12518, so I did not check that citation.

## 1. Definitions

- **Paper (arXiv:2611.34872, opened).** Conjecture 4 states: "The convex hull of outputs of entanglement-breaking Pauli channels on n qubits is the stabilizer polytope STAB_n." Since STAB_n ⊆ conv(outputs) trivially, this is the package's "EB_n ⊆ M_n".
- **Catalog (opened from the given URL).** The entry PC-002119 defines EB as "normalized Choi state is separable across input and output", with Pauli channels Σ p_P PρP. This matches the package.
- **Lemma 1 (EB_n = conv{a∘b}).**
  - Re-derived: λ_Q = 2⁻ⁿTr(Q E(Q)) = Σ_k μ_k t_{k,Q} w_{k,Q}.
  - Conversely, the channel 2⁻ⁿΣ_P Tr(PτPρ)PσP has E(Q) = x_Q(τ)x_Q(σ)Q exactly (using Σ_P ε(P,Q)ε(P,R) = 4ⁿδ_QR). So it is a Pauli channel and measure-and-prepare. Correct.
- **CP/PPT rows.**
  - Re-derived: J = 4⁻ⁿΣ λ_Q θ_Q Q⊗Q has eigenvalues p_P on the Bell basis. The partial transpose has eigenvalues q_P = 4⁻ⁿΣ ε(P,Q)θ_Qλ_Q.
  - This matches proof.md §1 and KEK Prop. 1 as quoted by Eriksson A.
- **L_n vertices.**
  - λ(D_S) = 1_S, because D_S(Q) = Q iff Q commutes with all of the Lagrangian S.
  - Pauli corrections give exactly the characters ε(P,·)|_S, because the symplectic form is nondegenerate.
  - So the vertex count is (number of Lagrangians) × 2ⁿ: 15·4 = 60 and 135·8 = 1080. All points lie on the sphere ‖λ‖² = 2ⁿ, so all are vertices.
  - I rebuilt the vertices from scratch (binary symplectic vectors, isotropic extension, character sums): **60 and 1080**.
- **K_n ⊆ M_n.** (e_I ± e_Q)∘x = e_I ± x_Q e_Q, which is a mixture of the Pauli vectors of (I ± Q)/2ⁿ ∈ STAB_n. Correct.
- **Lemma 2.** The Fourier step w_χ = Tr(ρ_a Π_{χs}) ≥ 0 is correct. Correct.

## 2. Theorem A: re-derivation and independent exact re-check

**Argument.** For pure α, β:

g·(a∘b) ≤ Σ|g_Q||a_Q||b_Q| ≤ ½Σ|g_Q|(a_Q² + b_Q²) = ½(⟨α⊗α|M|α⊗α⟩ + ⟨β⊗β|M|β⊗β⟩), with α⊗α ∈ Sym².

So M ≤ h on Sym² gives the bound h. By Lemma 1, EB₂ = conv{a∘b}. Hence every facet of L₂ holds on EB₂, and since L₂ is full-dimensional, EB₂ ⊆ L₂. A few further points:
- M = Σ|g_Q| Q⊗Q is real, because entries of Q⊗Q are i^{2k}·(±1).
- A real PSD form on the real span of Sym² is PSD on the complex span.
- The package's non-orthonormal basis is a congruence, so its use is fine.
- The Descartes sign test on a real-rooted charpoly is valid.

**Independent exact computation** (`redteam/rr_A2.py` and `rr_A3.py`; output in `rrA3_out.txt`):

| Check | Result |
|---|---|
| L₂ vertices (own construction) | 60 |
| cdd GMP facets | 1280. Each is valid on all 60 vertices, and each is tight on an affinely spanning set (exact rank 15). Tight-set sizes are 15, 30 and 45. |
| **Completeness (exact ridge closure)** | For every facet F, the ridges of conv(T_F) were computed with cdd. Each of the **44,192** (facet, ridge) incidences lies in exactly 2 listed facets, with **0 violations**. The dual graph of a polytope is connected, so the list is complete. |
| qhull cross-check | Stopped at ~840 MB (15-dim triangulation, over the 1 GB budget). Not needed, given the exact ridge closure. |
| Certificates (own code, different PSD method) | Exact symmetric LDLᵀ on P·(h·1 − M)·P with P = (1+SWAP)/2, 16×16 Fractions. **32 CP/PPT rows + 1248 Sym² facets, 0 uncertified.** |
| Sharpness | For **every** Sym² facet the test rejects h − 1/1000. So the quadratic bound is exactly tight on all 1248. |
| Package replay (on a scratch copy) | `exact_n2.py` gives 1280 = 32 + 1248, 0 uncertified, negative controls pass. This matches check_output.txt. |

**Literature cross-checks of Theorem A.** Each could have refuted it; none did.
- **Nathanson–Ruskai Thm 7, d = 4** (`rr_NR.py`).
  - The slice is λ = u on the 3 Paulis of one Lagrangian and v on the other 12.
  - Their exact EB region is CP ∩ {u + 4|v| ≤ 1}, with vertices (−1/3, 0), (0, 1/4), (1/3, −1/6) and (1, 0).
  - The slice of L₂ has **exactly the same 4 vertices** (exact cdd).
- **Lattice states** (`rr_lattice.py`, float LP over all 2¹⁶ subsets).
  - Among PPT lattice states ρ_I, "every point of I lies in a contained quadruple" ⇔ "ρ_I ∈ L₂" (counts by |I| are in `rrL_out.txt`).
  - All 60 PPT rank-4 states are cosets. This is consistent with Benatti–Floreanini–Liguori's claim that PPT rank-4 states are separable.
  - The 192 PPT rank-6 states outside L₂ match Eriksson A's 192 EC5 PPT-entangled vertices.
  - No separable state claimed in the literature lies outside L₂.
  - Side remark: every PPT, fully covered lattice state has a fractional quadruple cover. So the Benatti–Karbalaii 2013 conjecture holds and their rank-11 example is separable. This part needs only the LP plus their Thm 2, not Theorem A.
- **"Quadratic bound is essential" numbers** (`rr_lp.py`, float HiGHS). For the 1152-type facet (h = 2): 10/3 over PPT₂, 8/3 over PPT₂ ∩ {ℓ1 ≤ 3}, 5/2 over PPT₂ ∩ C₂ (176 anticommuting cliques), and 5/2 with both. These match proof.md:79–82.

## 3. Theorem B: independent exact re-check

`redteam/rr_B.py`, output in `rrB_out.txt`:

- **Exact arithmetic.** Pauli expectations were computed in exact Gaussian-integer arithmetic (amplitudes × 1000) from `cert_n3.json`. Purity check: Σa_Q² = Σb_Q² = 7. The integer witness equals 7·g exactly, with coefficients in {±1, ±3, ±5}.
- **Witness on the channel:** h·λ = 8603969609127/1000466052353 ≈ **8.5999616 > 7**. This equals 7 × the package's 8603969609127/7003262366471.
- **On L₃:** max over my own 1080 L₃ vertices = **7** (225 tight). max|h_Q| = 5 ≤ 7, so the inequality holds at all e_I ± e_Q points. Hence λ ∉ K₃.
- **EB is exact by construction.** λ = a∘b is realized by the explicit measure-and-prepare channel (Lemma 1, ⊇), whose Choi matrix Σ_P 2⁻ⁿ(PτP)ᵀ⊗PσP is manifestly separable.
  - Exact check: Σp_P = 1, and min p_P = 420173/8003728418824 ≈ 5.2·10⁻⁸ > 0 (very near the CP boundary, but exact).
  - Float check of the physical channel: diagonal PTM equals λ to 4.4·10⁻¹⁶, off-diagonal ≤ 1.2·10⁻¹⁶.
- **Seesaw:** max of the witness over EB₃ = 8.6 = 43/5 (60 starts). This matches proof.md:97.
- **Package replay:** `exact_n3.py verify` reproduces the package output.

**Restriction lemma (n > 3).** Re-derived. Restricting a vertex of L_{n+1} to the coordinates Q⊗I gives χ|_T·1_T, with T isotropic. That equals the average of χ'·1_S over all extensions χ' to a Lagrangian S ⊇ T, so it lies in L_n. The points e_I ± e_{Q⊗R} restrict to e_I ± e_Q or to e_I. λ⊗(1,0,0,1) = (a⊗z)∘(b⊗z) with z = |0⟩, so it is EB. Valid.
- Direct check at n = 4: the lifted witness g'(Q⊗I) = g(Q) has max **7** over all 2295 Lagrangians × characters of F₂⁸, while λ⊗(1,0,0,1) gives 8.59996.

## 4. Novelty

Sources I opened: KEK arXiv:2611.34872; Eriksson A and B (airr); Jung (zenodo 24978633); issue #423 and its 2 comments; the misterjac repo (README, log, proof @57fa666); the catalog entry; arXiv 0803.1778, 1301.3442, 2610.12000 and quant-ph/0611106.

**(A) EB₂ = L₂.**
- It is not in KEK, Eriksson A/B, Jung or #423.
- Eriksson A classifies the 252 PPT₂ vertices and proves EB₂ ⊊ PPT₂ and B₂ = STAB₂, but never characterizes EB₂ (I checked its §6 open questions).
- Jung §5 only says n ≥ 3 "requires controlling the facet values specifically for entanglement-breaking channels".
- The lattice-state literature (Benatti et al.; Patra–Hiesmayr 2026) has only the inner direction (the 60 plane states are separable) and sufficient regions. Nathanson–Ruskai has only a 2-parameter slice, which agrees exactly.
- So as far as I could find, it is **new**, and it can be framed more strongly as the complete separability criterion for 4⊗4 lattice Bell-diagonal states.
- Caveat: my searches were limited (standard web search and the papers above). Benatti–Karbalaii promised "a subsequent work", which I did not locate.

**(B) n = 3 obstruction.**
- #423's obstruction is a single 6-qubit channel E_f with the same real cubic-phase fiducial for measurement and preparation (λ = a∘a). Its proof says "Six is the smallest dimension where this construction can fail for a real cubic fiducial".
- It makes no general claim at n = 3–5. The #423 thread holds only intake/checker bot comments.
- The package's channel uses two different complex fiducials (a ≠ b) and gives EB₃ ⊄ K₃ (hence also EB₃ ⊄ L₃). It is **new** relative to #423 and the cited papers, and with Theorem A it is sharp.
- No other PC-2119 issue exists (GitHub search finds only #423). Eriksson A's n = 3 work is numerics on STAB₃ facets only.

## Reproduce

```
cd redteam   # referee's local workspace (not included); PY = python
$PY -u rr_A3.py rr_facets_L2.json   # Theorem A: cdd facets, ridge closure, LDL Sym^2 certs (~2 min)
$PY -u rr_B.py  <package>/submission/cert_n3.json
$PY -u rr_face.py <package>/submission/cert_n3.json
$PY -u rr_NR.py rr_facets_L2.json ; $PY -u rr_lattice.py ; $PY -u rr_lp.py
```

Resource notes:
- Everything ran within 2 cores and 1 GB.
- My own processes were stopped by PID only: 35292 (slow cdd H→V step, replaced by the ridge check) and 18960 (qhull near 840 MB).
- Nothing was posted anywhere.
