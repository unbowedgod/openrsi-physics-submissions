# PC-842 adversarial referee report (2026-12-11)

_Copied into the package after review. Line references are to the package as reviewed. Issues 1–4 below were
applied afterwards as wording fixes (see log.md); optional issue 5 was not. The math is unchanged._

**Claim under review.** For kagome bond percolation, p_c < 21019/40000 = 0.525475. The method is #221's two-terminal
kagome/martini substitution comparison on a 2-cell block with 10 exposed terminals, at martini (s,t) =
(64597/80000, 524989/1000000).

**Verdict: SOUND.** I found no mathematical or computational gap. The issues below are wording and credit only.

The package was not modified. My scripts and outputs (`my_check.py`, `one_cell.py`,
`out_main.txt` and `out_one_cell.txt`) are kept in the work directory, not in this package. They ran on 1 thread with about 120 MB RSS. The full run took about 6 min.

---

## 1. Method validity

### 1a. Is the two-terminal reduction valid? Yes, for this purpose.

I opened #221 (body and all comments, read through the public API) and a local copy of its materials (napoles-uach/pc-842-kagome-percolation).
#221 does not prove stochastic domination. It certifies only the inequalities
R_K(η,A,B) ≥ R_M(η,A,B), where R(η,A,B) = P(A ~ B in η ∨ π).

The lemma in PROOF.md §2 (`submission/PROOF.md:51-69`) is correct. Fix o and z outside the interior of the block β
and condition on every bond outside β. Then:
- the exterior cluster of o meets β's terminals inside a single η-class, because those terminals are joined through o;
- o ↔ z holds iff the two classes are merged by η ∨ π, since every path alternates between exterior segments and
  segments inside β;
- the law of the exterior is the same whether β is a kagome or a martini block.

So replacing one block changes P(o↔z) by E[(R_K − R_M)·1{case 3}] ≥ 0, whatever the other blocks are.

This is strictly weaker than WYH's stochastic ordering, because {A~B in η∨π} is one particular up-set of π. That
explains why it gives a better number (0.525534 for 1 cell, against 0.526750 for 1 cell with full domination in WYH
2015 §3.7). The argument does not depend on the number of terminals: it carries over verbatim to 10 terminals.

The certificate checks **all** set partitions η, so no planarity assumption is needed. In particular, the
identifications made by z_n and the exterior wirings that only a non-planar layout would realise are all covered.

### 1b. Direction of the comparison: correct

R_K ≥ R_M on every event gives P_K(o↔z_n) ≥ P_M(o↔z_n) on every G_n. Hence θ_K(p) ≥ θ_M(s,t) > 0, so p_c ≤ p.

For the upper side the checker uses d = P_K − P_M with sgn = +1 (`check_exact.py:147,166`). My checker computes
R_K − R_M directly and gets the same sign and value. The strict inequality p_c < p (PROOF.md:81-83) follows from
continuity in p of finitely many polynomials, with (s,t) fixed.

The exhaustion in PROOF §3 is fine:
- any infinite path from o first leaves Λ_n at a boundary terminal, so the events decrease to {|C(o)| = ∞};
- o is an exposed tip of the tiling, so it is never interior to a block;
- z_n is an identified boundary vertex.

### 1c. Is the block a valid substitution unit? Yes

I checked this independently from coordinates (`my_check.py` step A). Kagome vertices are the midpoints of a
triangular lattice T, and the selected hexagons are one 3-colour class of T.

- Up and down triangles alternate around the selected hexagon, so even triangles are up (package convention).
- B, the cell translated in the direction of A's tip 0, has the same colour.
- The only vertex the two cells share is A.tip0 = B.tip3. It is up in A and down in B, so in martini it sits on A's
  kept triangle and on B's star. The 10 exposed terminals are distinct.
- Every kagome triangle lies in exactly one selected cell: no overlaps were found in a 13×13 patch, and every
  triangle in a 7×7 core is covered. So the cells partition the bonds.
- Blocks are translates along the dimer direction e1, so the tiling is valid. Kagome and martini use the same blocks
  with the same terminals: the martini cell is the kagome cell with its down triangles replaced by stars whose
  centres are interior.

My block support has 9,333 partitions in both models, which matches the package.

### 1d. Is (s,t) supercritical by the exact criterion? Yes

Recomputed from the source:
- I enumerated the 6-bond generator (triangle t plus three arms s, terminals at the arm ends) with sympy.
  P(all three joined) − P(no two joined) equals the WYH 2015 §2 polynomial
  2s³t³ − 3s³t² − 3s²t³ + 3s²t² + 3s²t − 1 identically.
- Sanity checks: F(1/√2, 1/√2) = 0; F(1,t) = −(t³ − 3t + 1); F(s,1) = −(s³ − 3s² + 1).
- Exact value: F(64597/80000, 524989/1000000) = 36442274913727301356600737/256000000000000000000000000000000
  ≈ +1.4235e-7 > 0. This is the same fraction as the package. Also t − t_c(s) = +8.87e-8.

The rigorous source is Bollobás–Riordan 2010, **Corollary 2.3** (arXiv 1001.4674v2, which I opened in full). For a
labelled 3-uniform plane hyperlattice that is isomorphic to its dual, H(p) percolates if p_ABC > p_∅. Here:
- the hyperlattice is the self-dual triangular one: star centres are the vertices, and up-triangle generators are
  the hyperedges;
- the generator is D3-symmetric, so the labelling does not matter;
- F = p_ABC − p_∅.

So F > 0 implies percolation directly, with no "critical surface plus monotonicity" step needed. Finite energy then
gives θ_M > 0 at a kagome vertex.

## 2. Exhaustiveness

The exterior set needs all set partitions of the 10 terminals. My own restricted-growth enumeration gives:
- 115,975 partitions, equal to Bell(10) from the Bell triangle;
- 1,146,931 events, equal to Σ_k S(10,k)·C(k,2);
- 16,796 non-crossing partitions (Catalan(10)) carrying 218,790 events.

All four numbers match the package.

## 3. Exact recomputation (independent code)

My implementation shares no code with the package:
- **Cell law.** I compose per-triangle corner patterns (5^6 states, using the exact pattern laws of a triangle and a
  star) instead of enumerating 2^18 bonds.
- **Block.** I glue the two cells on real vertex ids built from coordinates.
- **Partitions.** I use my own enumeration.

Cross-validation against #221 (`out_one_cell.txt`): my 1-cell law reproduces #221's exact minima 1.295381479999e-7
(upper witness) and 1.104820683049e-5 (lower witness), each over 856 events. The main witness with 1 cell fails at
−9.1788e-5, as the package states.

Results for the main 2-cell witness (`out_main.txt`):

- **Float screen of all 115,975 η (1,146,931 events).** The minimum is 7.531337094862e-6. The rigorous
  rounding-error bound is (S+2)·2^-52·Σ|d| ≈ 6.4e-14, and every margin exceeds it. So the screen alone proves
  positivity for every event. The largest |exact − float| difference observed was 2.4e-18.
- **Exact Fraction recomputation** on 2,100 η: 2,000 chosen at random (seed 842) plus the 100 η with the smallest
  margins, 20,281 events in all. Every margin is positive. The exact minimum is
  `529970733344112269132348352100183202…516691/70368744177664000…000`, identical to the package fraction
  (`check_output.txt`, R1, R2 and R3).
- **Binding event.** η = {A.1,A.2,A.3} | rest, pair (0,1). It is tied exactly with its mirror image
  {A.3,A.4,A.5} | rest, which comes from the reflection through the A–B axis (a symmetry of both blocks). Only five
  events have a margin below 1e-5. The smallest margin over *crossing* η is 2.44e-5, which supports "planarity not
  needed".

## 4. Novelty

**Tracker.** I ran GitHub searches on "kagome" and "842" in OpenRSI-Foundation/physics-commons. The only PC-842
items are #89 (the problem) and #221 (accepted, Audited, 0.523680100 ≤ p_c ≤ 0.525533999). #221's comments
contain nothing newer. #221's own roadmap lists the 2-cell block as future step 3 (`PC-842-estrategia.md:62`), and
its repository contains no 2-cell two-terminal computation.

**Literature.** No deterministic upper bound below 0.525534 was found.
- WYH 2015 gives 0.526750 (opened).
- Wierman 2017 gives 0.526490, as quoted in #89 and #221 (I did not open the paper).
- Semantic Scholar lists the papers citing WYH 2015 and Wierman 2017. None has a newer rigorous kagome bond bound.
- An arXiv search for abs:kagome AND "bond percolation" found nothing after 2020-09.
- Not deterministic bounds:
  - Riordan–Walters 2007, a 99.9999% *confidence* interval [0.52415, 0.52465] (quoted in WYH 2015). It is tighter,
    but probabilistic.
  - Ziff–Scullard, arXiv 0812.0181 (abstract opened): a linear P3(P0) approximation that only "appears to provide a
    rigorous upper bound". No proof.
  - Scullard–Jacobsen, arXiv 1910.12376 (abstract opened): critical-polynomial estimates. These are numerical, not
    proven bounds.

The improvement is real but incremental: 5.9e-5, about 5% of the remaining gap.

## Issues (none affects soundness)

1. **Cite the exact theorem.** `submission/PROOF.md:29-30,113-114` and `README.md:63,89` cite Bollobás–Riordan only
   through its abstract ("self-duality implies criticality"). Cite **Corollary 2.3** (p_ABC > p_∅ ⇒ percolation for
   self-dual labelled 3-uniform hyperlattices) and say in one line that F = p_ABC − p_∅ for this generator. That is
   exactly the implication used.
2. **Credit the leaf-cell argument.** PROOF.md §6 (`:118-127`) and the issue Notes present the leaf-cell dead-end
   argument for the lower side as the package's own. #221's `rigorous/leaf_screen.py` docstring already states it,
   for full domination. Credit it there.
3. **Name the gap from #89.** #89 asks for "a monotone coupling showing that the kagome cell dominates". Add one
   sentence to the issue saying that the certificate is the two-terminal criterion of #221, which is weaker than
   stochastic domination and does not give a coupling, and that PROOF §2 shows it suffices. This pre-empts the
   reviewer question. #221 was accepted on the same basis.
4. **Soften "this block shape is exhausted".** At `README.md:31-32` and in the issue Notes, the claim rests on a
   float scan along the critical curve using the 218,790 planar events. It is not proved. Say "a float scan
   indicates".
5. **Mention the tie (optional).** The binding event is tied with its mirror image (see §3).

## Summary

The method is valid, and it carries over from 6 to 10 terminals unchanged. The direction is right, the tiling is
consistent, and (s,t) is supercritical by an exact computation plus BR 2010 Cor. 2.3. The exterior set is complete
(Bell(10)). Independent exact and rigorously bounded float recomputation reproduces the minimum margin
+7.5313e-6 as the identical fraction, and every one of the 1,146,931 events is positive. No better deterministic
upper bound was found.
