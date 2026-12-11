# PC-2119 work log

Problem: do entanglement-breaking (EB) Pauli channels map every n-qubit state into STAB_n?
(Kitzinger–Eisert–Kunjwal, arXiv:2611.34872, Conjecture 4.)

Limits on this machine: at most 3 cores and 1.5 GB RAM. All BLAS thread counts are pinned to 3.

## Literature check (R0)
- arXiv:2611.34872, v1 (HTML read via a sub-agent).
  - Theorem 2(vi) states B_1 = STAB_1 and B_2 = STAB_2, where B_n = conv{E(rho): E a PPT Pauli channel}.
  - EB is a subset of PPT, so **Conjecture 4 is already settled for n = 1, 2.** n=1 is analytic; n=2 is a computer-assisted vertex enumeration that uses Müller-Hermes' extremal rays of PPT_2 and the Λ-polytope.
  - For n = 3 the paper shows STAB_3 ⊊ B_3 with the "flag" PPT channel (λ = 1/3 on 21 Paulis). So PPT-type relaxations alone cannot settle n = 3.
- Tracker issue #423 (misterjac) covers special cases only: cubic-phase channels up to 5 qubits, plus a 6-qubit obstruction showing that EB_6 is not contained in the set of mixtures of stabilizer-basis dephasings.
- A. B. P. Junior et al. (arXiv:2504.12518; the page was opened and the sentence confirmed via a fetch summary): "For the 3-qubit case, a full facet enumeration is intractable."
- Jung 2026 (zenodo 24978633), title "PPT Pauli channels generate the two-qubit stabilizer polytope": n=2 is known again, independently.
- Eriksson (airr ARR-2026-5653...): the section heading "Unconditional B2 = STAB2" says the same.

So the novelty target is n = 3. n = 1 and n = 2 serve only as sanity checks and method validation.

## R1, part 1: reformulation and the n=2 facets
- `r2_reformulation.py` checks the reformulation numerically for n = 1, 2, 3. All deviations are ≤ 4.4e-16. It covers:
  - EB Pauli channel eigenvalues: lambda ∈ conv{a∘b}.
  - The output Pauli vector: lambda∘x.
  - The trilinear operator W = sum_Q f_Q Q⊗Q⊗Q, with no 2^-n factor when x_Q = Tr(rho Q).
  - The decoder form: a∘b∘c = Pauli vector of Phi^{⊗n}(r1⊗r2⊗r3^T), where Phi is the bit-flip-code decoder (syndrome measurement plus correction) with Phi*(X,Y,Z) = (XXX, -YYY, ZZZ).
- `facets_n2.py` (cddlib, exact GMP) finds 22320 facets of STAB_2 in 8 Clifford orbits, of sizes 5760, 5760, 3840, 2304, 2304, 1920, 240 and 192. The total matches the literature count of 22320.
- **The tripartite PPT relaxation is NOT tight, even at n = 1.** For the facet x+y+z <= 1 the PPT value is sqrt(3) = 1.7320508. The fully-PPT entangled state (I + (XXX+YYY+ZZZ)/sqrt3)/8 attains it: XXX, YYY and ZZZ pairwise anticommute, and partial transposes only flip the sign of YYY. So PPT-on-all-cuts cannot certify any facet.
- The n=2 run with cvxpy used about 3.2 GB of working set, which is over budget. I killed it by PID 33892.
- Structural fact: in the Bell basis of parties (1,2), W = sum_P |Phi_P><Phi_P| ⊗ G_P. So max over products = max_{p in EB_n} lambda_max(sum_P p_P G_P). This is a convex function maximised over EB_n, so it suffices to check the extreme points of any polytope P ⊇ EB_n. This is the paper's B_2 method with P = PPT_2.
- Sufficient condition for the conjecture: EB_n ⊆ L_n := conv{lambda of Pauli-corrected stabilizer dephasings} = conv{a∘s : s a stabilizer state}. If lambda ∈ L_n, the channel is measure-and-prepare with stabilizer preparations. Issue #423 shows EB_6 ⊄ L_6. Open question: n = 3.

## R1, part 2: n=3 numerics and the EB_n vs L_n threshold
- `n3_search.py` runs an adversarial LP-dual-witness search with eigenvector seesaw. Gauge <= 1 means "inside".
  - n=2: test A (a∘b∘c ∈ STAB_2) gives max gauge 1.0000000000. Test B (a∘b ∈ L_2) gives 1.0000000000.
  - n=3, 15 restarts (seed 1): **test A gives max gauge 1.0000000000** (the conjecture holds numerically, matching the sibling scout). **Test B gives 1.1251150951 > 1, so EB_3 ⊄ L_3.**
- `n3_targeted.py` starts test A from the EB-not-in-L_3 pair. Joint optimisation of (a,b,c) still gives max 1.000000000000. With lambda fixed and c varied (200 restarts), max gauge_STAB = 0.7414. So that channel maps into STAB_3 numerically with a margin.
- `k_search.py` uses K_3 = conv(L_3 ∪ {e_I ± e_Q}) ⊆ M_3 := {lambda : lambda∘D ⊆ STAB}. It finds max gauge 1.2285714286 = 43/35 > 1 (25 restarts, seed 3), so EB_3 ⊄ K_3 either.
- `ppt2_in_L2.py` (exact): PPT_1 = L_1 (6 vertices). PPT_2 has 252 vertices, of which 192 lie OUTSIDE L_2 (min slack -4/3). L_2 has 60 vertices and 1280 facets.
  - The theta convention of KEK Prop. 1 was re-derived numerically from the partial transpose of the Choi matrix.
- `eb2_in_L2.py` / `l2_orbits.py`: the L_2 facets fall into 4 orbits (16, 96, 16, 1152) under (unsigned Clifford permutations) × (Pauli signs). Note that channel eigenvalues transform WITHOUT the Clifford signs. Results per orbit:
  - orbits 16 and 16: the exact max over PPT_2 vertices equals h = 1.
  - orbit 96: PPT max is 5/3, but the support {IY, IZ, XX, YX, ZX} is pairwise anticommuting, so the Cauchy–Schwarz clique bound gives 1 = h.
  - orbit 1152 (h = 2): PPT max is 10/3, PPT∩C max is 5/2 (exact cdd LP), seesaw gives 2. The quadratic bound g·(a∘b) <= 1/2 sum|g_Q|(a_Q^2+b_Q^2) <= lambda_max(Pi_sym sum_{Q in supp} Q⊗Q Pi_sym) = 2 = h. **Closed.**
  - ⇒ **EB_2 = L_2**: every 2-qubit EB Pauli channel is a mixture of Pauli-corrected stabilizer dephasings. This is a facet-free proof of Conjecture 4 at n=2, and the property already fails at n=3. Exact replay still TODO.
- cvxpy memory incidents: the DPS2 run hit about 6.2 GB (PID 26572) and was killed by PID. I switched to exact polytope methods and eigenvalue certificates.

## R3: exact certificates
- `exact_core.py` is a float-free re-implementation. It has label-level Pauli algebra with exact phases, a Clifford BFS for stabilizer states (counts 6/60/1080), Lagrangian characters built independently (6/60/1080), and Gaussian-rational state expectations.
- `exact_n2.py` (Theorem A: EB_2 = L_2):
  - cddlib GMP gives L_2 full-dimensional, with 60 vertices and 1280 facets.
  - Every facet is certified individually, with no symmetry argument. 32 facets are literally CP or PPT rows (4^n p_P >= 0 or 4^n q_P >= 0). The other 1248 are certified by `h*1 - sum|g_Q| Q⊗Q >= 0 on Sym^2(C^4)` (exact FLINT characteristic polynomial, Descartes sign test with degree parity).
  - Negative controls pass: the test rejects h = 199/100 for the 1152-type facet and h = 1 for a CP-row facet.
- `exact_n3.py verify` (Theorem B at n = 3):
  - The states have Gaussian-rational amplitudes (denominator 1000), and the witness is integral (coefficients ±1, ±3, ±5 on all 63 Paulis).
  - Exact checks: max over the 1080 L_3 vertices = 7, max |g_Q| = 5 <= 7, and g.lambda = 7 * 8603969609127/7003262366471 = 8.5999... > 7. So lambda ∈ EB_3 \ K_3.
  - The witness is tight on 225 vertices, and rank[1 v] on them is 63. That makes it a FACET of L_3. (Corrected 2026-12-11 after the referee review: this line first said "a face of codimension 2, not a facet". But the tight points lie on a hyperplane off the origin, so rank[1 v] <= 63 always, and 63 means a facet. Exact check: `n3_facet_rank.py`.)
- Restriction lemma, proved in proof.md: if EB_n ⊄ K_n then EB_{n+1} ⊄ K_{n+1}. So EB_n ≠ L_n for all n >= 3, and the threshold n = 3 is sharp.

## R2: red team
- `r2_redteam.py` re-implements both checks in numpy (`pauli.py`), independently of exact_core:
  - 20000 random pure, mixed and near-stabilizer pairs give min L_2 facet slack +4.9e-6.
  - The n=3 witness is rebuilt from the numpy stabilizer list with max g.v = 1.000000000000 and g.lambda = 1.2285659395.
  - The physical measure-and-prepare realisation of the n=3 channel matches a∘b to 5.6e-16, is CPTP, and is a Pauli channel (off-diagonal PTM < 1e-16).
- Is it implied by known lemmas? The LP max of the 1152-orbit facet is 8/3 over PPT_2 ∩ {l1 <= 3} (Eriksson's Lemma 1 ceiling) and 5/2 over PPT_2 ∩ C_2 ∩ l1. So EB_2 = L_2 is NOT implied by PPT plus the l1 ceiling plus the anticommuting-clique bounds. The Sym^2 quadratic inequality is essential.
- Larger n=3 conjecture sweeps (seeds 11 and 12, 150 restarts each): max gauge_STAB = 1.0000000000 both times, and max gauge_L = 1.2285714286 = 43/35 both times. That suggests 43/35 is the true maximum of gauge_L over EB_3.

## Novelty check (sources opened, PDFs text-extracted locally in isolation)
- Eriksson A (airr ARR-2026-5653A5SAM19S2T7V, 26 Nov 2026):
  - Classifies the 252 vertices of PPT_2 (60 dephasings plus 192 in the EC5 orbit).
  - Gives EB_2 ⊊ PPT_2 via the l1 ceiling 2^n - 1, and proves B_2 = STAB_2 exactly.
  - Already has the triple Schur product reformulation and n=3 numerics on 12 STAB_3 facets.
  - It does NOT state EB_2 = conv(dephasings), and has no n=3 obstruction.
- Eriksson B (ARR-2026-6EX7ATR41199ZSPB, 27 Nov 2026): depolarizing family and flag spectra. Nothing on EB_n vs L_n.
- Jung (zenodo 24978633, v1.0.1, 8 Dec 2026): an exact re-check of B_2 = STAB_2 and of conv EB_2-outputs = STAB_2. Its Section 5 says n >= 3 needs EB-specific control. No dephasing characterisation.
- Issue #423: obstruction to stabilizer-mixture preparations at n = 6 within the cubic-phase family, and positive results for cubics up to n = 5. Ours is a general n = 3 obstruction, sharp since n = 2 holds.
- Credit: the reformulation is Eriksson A's "triple Schur product". The decoder form Phi^{⊗n}(r1⊗r2⊗r3^T) is ours.

## Verdict
PARTIAL.
- New: (A) EB_2 = L_2, exact. (B) EB_n ⊄ K_n ⊇ L_n for every n >= 3, with an exact n=3 certificate.
- Interpretation: Conjecture 4 at n >= 3 cannot be proved by stabilizer-preparation (input-independent) decompositions.
- NOT proved: Conjecture 4 for n >= 3. Numerically it holds at n=3 (max gauge exactly 1 over more than 300 adversarial restarts). The obstruction channel maps all tested inputs to gauge <= 0.74.
- Method notes: the tripartite PPT relaxation fails already at n=1, and a full facet enumeration of STAB_3 is intractable (Junior et al., arXiv:2504.12518), so the suggested facet-by-facet SDP route cannot reach n=3.

## Referee review and fixes (2026-12-11)
- An adversarial referee (Claude Code, review sub-agent) returned **SOUND**: no mathematical gap. Its report is copied as `referee_report.md`, with local paths removed. Main checks:
  - completeness of the 1280 L_2 facets by an exact ridge-closure certificate;
  - independent exact PSD certificates (LDL^T) for all facets;
  - exact recomputation of the n = 3 witness;
  - the restriction lemma checked directly at n = 4.
- Fixes applied; the math is unchanged:
  1. Overclaim narrowed in proof.md (intro and §5 "Interpretation"). Theorem B rules out certificates λ ∈ K_n (stabilizer-dephasing mixtures plus e_I ± e_Q), not all input-independent decompositions. This now matches README and issue_draft.
  2. The n = 3 witness is a FACET of L_3, not a face of codimension 2. Fixed in proof.md, the R3 line above and the label in `n3_obstruction_numerics.py`.
     - That script was rerun (107 s, 1 core). Lines (ii) and (iii) are unchanged; only the label on line (i) changed in check_output.txt.
     - New `n3_facet_rank.py`, adapted from the referee's rank check to exact_core: exact FLINT rank 64 over all 1080 vertices and 63 on the 225 tight ones. It was added to `r3_replay.sh`, and its output was appended to check_output.txt.
  3. Added the lattice-state literature (Benatti–Floreanini–Liguori 0803.1778, Benatti–Karbalaii 1301.3442, Patra–Hiesmayr 2610.12000, Nathanson–Ruskai quant-ph/0611106 Thm 7).
     - Added the equivalent form of Theorem A: a two-ququart lattice Bell-diagonal state is separable iff it is a mixture of the 60 dephasing (Choi) states.
     - Noted that KEK's own n = 2 result is numerical, as the paper says.
  4. Added a referee line to README, regenerated SHA256SUMS, and removed __pycache__.
