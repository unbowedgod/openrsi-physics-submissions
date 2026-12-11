# Problem 34: no line holds exactly five bodies in a central configuration of eight equal masses

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/522

**Problem.** Physics Commons Problem 34, `central-configurations-n8` (planar central configurations of 8 equal masses).

## Result

Normalisation: unit masses, multiplier λ = 1, so a central configuration (CC) solves

    F_i(q) = Σ_{j≠i} (q_j − q_i)/|q_j − q_i|³ + (q_i − c) = 0,   c = centre of mass.

**Theorem A.** In a planar CC of eight equal masses, no line contains exactly five bodies.

**Theorem B.** Up to similarity and relabelling, exactly two planar CCs of eight equal masses have a line with at
least five bodies:
- the collinear (Moulton) CC, and
- the CC with six collinear bodies and two mirror-image bodies off the line (two reflection axes;
  I = Σ|q_i − c|² = 16.8384859…; "class 2" in `submission/code/classes_n8.json`).

**Corollary C.** Every other planar CC of eight equal masses, in particular any CC without a reflection axis, has at
most **four** bodies on every line.

**What is known and what is new.**
- **7 + 1 is published.** If n − 1 bodies of a CC are collinear, all of them are (any masses, n ≥ 4): D. L. Ferrario,
  *Central configurations and mutual differences*, SIGMA 13 (2017) 021, Corollary 4.4 (arXiv:1608.00480). #157 also
  excludes 7 + 1 for eight equal masses.
- **The symmetric and "six or more" cases follow from accepted Commons results.** #157 (Y. Soga) proved that six
  bodies on a line force a reflection, so a noncollinear eight-body CC without a reflection axis has at most five
  bodies on any line. #175 accounts for all 18 CCs of eight equal masses with any nonidentity symmetry; none of them
  has exactly five bodies on a line, and only the collinear CC and class 2 have six or more. Together (with Ferrario
  for 7 + 1) these give the "six or more on a line" part of Theorem B and Theorem A for symmetric CCs.
- **New here: no asymmetric CC of eight equal masses has exactly five bodies on a line.** This is the case #157 left
  open. It gives Corollary C: any 21st class, which must be asymmetric (#94, #175) and lie in the width window of #175,
  has at most four bodies on any line.

The computation proves Theorems A and B in full without using Ferrario, #157 or #175, so on the known part it is an
independent cross-check, not new content. It does rely on the radius bound of #79 (D. Titov).

This is a partial result toward completeness. It is not a completeness proof and it does not find a new class.

## Method

1. **Gauge.** Put the line on the x-axis. Use translation to set c_x = 0. Order the line bodies x₁ ≤ … ≤ x₅ and the
   off-line bodies u₁ ≤ u₂ ≤ u₃. Reflect y → −y so that c_y ≥ 0 and x → −x so that x₁ + x₅ ≥ 0. Use the radius bound
   |q_i − c| ≤ 2.4758202767527, imported from #79 (D. Titov). We read its proof, which bounds each projection by
   prefix sums of the collinear equilibrium. This leaves 11 variables z = (x₁..x₅, u₁..u₃, v₁..v₃) with one linear
   constraint. If a line holds six or more bodies, any five of them are taken as the line bodies, so Theorem B is
   covered as well.
2. **Branch and bound** (`code/bb5.py`, Numba, IEEE double). Each operation is rounded to nearest, then pushed
   outward by |x|·2⁻⁵¹ + 10⁻³⁰⁰. If a pair-term denominator underflows (a pair-distance bound below about 10⁻¹⁵⁰),
   the pair-term bound is +∞, and `frange` asserts lo ≤ hi for every pair-term interval (added after the referee
   report; see "Referee" below). A box is closed by one of four tests:
   - contraction by the gauge and radius constraints;
   - interval enclosures of all 16 equations, with exact ranges of dx/r³ over rectangles (monotonicity in dy², and a
     unimodal function of dx with closed-form maximum 2/(3√3 B²));
   - for colliding groups, the cluster-sum equations and the identity Σ_{i∈C}|q_i − c|² = Σ_{i<j∈C} 1/r_ij + F_C
     (Moczurad and Zgliczyński 2019, §4.2 and Lemma 12, rederived here for c ≠ 0);
   - containment in a verified uniqueness box (step 3).
3. **Known solutions with a body on the line.** 100 embeddings of the collinear CC and of class 2 into the gauge
   (`code/embed.py`). These are 50 distinct embeddings (40 from the collinear CC, 10 from class 2), each listed twice:
   `embed.py:46` records every line with six or more bodies in both orientations, and the two copies differ by about
   2.5·10⁻¹⁶. The duplicates are harmless, and the 100 cubes below come in 50 near-coincident pairs. The square 11 × 11 subsystem is chosen by pivoted QR. Krawczyk's operator (mpmath.iv, 80 bits)
   verifies uniqueness on cubes of radius 3.0001·10⁻⁴ (`code/krawczyk.py`, `code/krawczyk_sym.py`). Each cube is
   centred so that it is exactly invariant under the reflection T_e (v → −v, with the two mirror bodies swapped for
   class 2). Uniqueness plus invariance imply that the only zero in the cube satisfies T_e z = z, so some off-line
   body lies on the line.
4. **Existence** (`code/exist_embed.py`, mpmath.iv with interval forward-mode AD). Krawczyk on the reduced square
   systems, on the collinear subspace for class 0 and the mirror-symmetric subspace for class 2, places an exact CC
   inside every uniqueness cube. That CC is therefore the unique zero there, which gives Theorem B.

Proof of A and B: every box of the gauge-fixed domain is either excluded or lies inside one of the 100 cubes (50
distinct), and each cube's only CC is the collinear CC or class 2.

## Verification record (full text: `check_output.txt`)

| run | chunks | boxes | leaves | unresolved | CPU-s |
|---|---|---|---|---|---|
| **R3 clean replay, fixed code** `submission/runs/replay_fix` (verified symmetric cubes, chunks of `replay_sym`) | 4378 | 99,321,548 | 49,662,963 | 0 | 522 |
| R1 `submission/runs/full1`, pre-fix code (boxes `kboxes.npy`, each inside a verified symmetric cube) | 2562 | 99,322,252 | 49,662,407 | 0 | 9,475 |
| R3 `submission/runs/replay_sym`, pre-fix code (verified symmetric cubes, different chunking from R1) | 4378 | 99,321,548 | 49,662,963 | 0 | 6,344 |

- R3 with the fixed code repeats the pre-fix replay exactly: all 11 counters agree in each of the 4,378 chunks,
  including the 36,128 Krawczyk-cube leaves and 0 unresolved boxes, so the underflow branch never fired. CPU-s is
  the summed per-chunk time; it depends on the machine and its load, not on the work done.
- R1 leaf verdicts: contraction 852,443; single-body x-equation 18,210,556; single-body y-equation 16,069,976;
  cluster-sum x 4,408,485; cluster-sum y 4,040,821; cluster identity 6,043,998; Krawczyk cube 36,128. The tree count
  satisfies boxes = 2·internal + roots exactly.
- R2 independent audit. A separately written pure-Python/mpmath.iv checker (`code/audit_check.py`) uses naive
  interval arithmetic, computes c as the centre of mass without the gauge shortcut, and uses no Numba code. It
  re-proved **406 of 406** leaves sampled at random from 40 random chunks; 8 of them needed up to 43,003 sub-boxes.
- Pair-term ranges were checked against 20,000 random rectangles with 162,000 samples each: 0 violations. No tiny box
  around any of the 100 true solutions is ever excluded. 2/(3√3) is rounded upward by 2.26 ulp. After the fix
  (`code/test_underflow.py`): the referee's failing inputs give +∞, rectangles with endpoints down to 10⁻³²⁰ give
  0 violations against 200-bit mpmath, and the lo ≤ hi assertion fires on NaN input.
- Krawczyk: 100 of 100 cubes (50 distinct) verified, exactly invariant, each containing the cube used in R1
  (margin ≥ 8.5·10⁻⁶). Existence: 100 of 100.

Numerical census (R1, `code/search.py`): 100,000 random Newton starts found 20 classes for n = 8; the same code found
5, 9 and 14 classes for n = 5, 6, 7. No class has a line with exactly five bodies. The closest are class 5 (the fifth
body is 0.057 from a line) and class 1 (0.077).

## Referee

- **Adversarial referee, 2026-12-11 (Claude Opus 5.5, red-team sub-agent): GAP FOUND (fixable, minor) → fixed.**
  Full report: `referee_report.md`. The gap: `fmax`/`hpt_hi` in `bb5.py` gave a negative or NaN "upper bound" when a
  pair-distance bound fell below about 10⁻¹⁵⁰. The run never reached that range (the smallest positive pair-gap endpoint
  the referee saw in 3.17M replayed boxes was 3.9·10⁻²⁰), but the soundness argument did not cover it. Fixed with the
  underflow guard and the lo ≤ hi assertion, then R3 rerun with identical counts in every chunk. The referee's main
  checks, all passed: the reduction is exhaustive and `chunks.npy` regenerates bit-identically; 12 chunks (1.58M
  boxes) replayed with identical stats; #79's proof read line by line with no gap found; the symmetry argument and
  the exact invariance of every cube confirmed; 408 of 408 sampled leaves re-proved by independent mpmath.iv code;
  100 of 100 Krawczyk cubes re-verified by independent code. Novelty was reframed as above (Ferrario 2017, #157, #175),
  and the 100 embeddings are now described as 50 distinct ones listed twice.

## Limits and assumptions

- **Imported:** the radius bound of #79, a Commons result that is checker-accepted but not peer-reviewed. Its proof is
  short and public, and we read it. Without it the domain would have to use the published bound of Moczurad and
  Zgliczyński (Theorem 11, ≈ 12.48 in this normalisation), which is far too large for this computation.
- **Rounding:** soundness of the Numba code assumes IEEE-754 binary64 with round-to-nearest. Numba's default (no
  fastmath) is used. A fused multiply-add would still be covered by the outward push.
- **Audit scope:** the independent checker re-proved a random sample of leaves, not all 49.7 million.
- The official Problem 34 checker could not be run: the Hugging Face package is gated (HTTP 401 without a token). It
  scores certified class boxes and completeness covers, not exclusion theorems of this kind.
- Novelty: only the asymmetric exactly-five case is new (see "What is known and what is new"). #157 states it as open
  for eight equal masses. Neither we nor the referee found it settled (Moeckel's notes on central configurations,
  Moczurad–Zgliczyński 2019, Doicu–Zhao–Doicu 2022, Ferrario 2002 and 2017, Drory 2024, web searches), but this was a
  targeted search, not a full review of the literature.

## Sources

- M. Moczurad, P. Zgliczyński, *Central configurations in planar n-body problem for n = 5, 6, 7 with equal masses*,
  Celest. Mech. Dyn. Astron. 131 (2019); arXiv:1812.07279 (https://arxiv.org/abs/1812.07279). Exclusion tests §4,
  Lemma 12, Krawczyk §6.3, CPU times Table 4.
- D. L. Ferrario, *Central configurations and mutual differences*, SIGMA 13 (2017) 021, arXiv:1608.00480
  (https://arxiv.org/abs/1608.00480), Corollary 4.4: the 7 + 1 case, for any masses.
- Physics Commons issues: #79, D. Titov, the radius bound this proof imports
  (https://github.com/OpenRSI-Foundation/physics-commons/issues/79, proof at
  https://github.com/DTitovAI/physics-commons-problem-34); #157, Y. Soga, 7 + 1 and 6 + 2 for eight equal masses and
  the open five-body case (https://github.com/OpenRSI-Foundation/physics-commons/issues/157); #175, the 18 symmetric
  CCs and the width window (https://github.com/OpenRSI-Foundation/physics-commons/issues/175); #94, #168, #37, #87.
- D. L. Ferrario, arXiv:math/0204198, and A. Doicu, L. Zhao, A. Doicu, CMDA 134, 29 (2022), for the numerical count
  of 20 (opened by the referee for the novelty check).

## Reproduce

Requires Python 3.11, NumPy, SciPy, Numba ≥ 0.60 and mpmath 1.3. Run from `submission/code/`, with data files in the
same folder.

    python search.py 8 100000 4 classes_n8.json   # census (about 8 min)
    python embed.py                               # 100 entries = 50 distinct embeddings, each twice
    python krawczyk.py && python krawczyk_sym.py  # uniqueness cubes (about 20 min)
    python exist_embed.py                         # existence (about 5 min)
    python test_underflow.py                      # underflow guard and lo <= hi assertion (about 1 min)
    P34_KBOXES=kboxes_sym.npy python driver.py ../runs/replay 3000 3e7 4   # exclusion; the fixed R3 took 2.5 min wall on 4 workers (timing depends on the machine)
                                                  # (Windows cmd: set P34_KBOXES=kboxes_sym.npy first)
    python summarize.py ..                        # prints the report in check_output.txt (expects runs/ beside code/)
    python audit_sample.py ../runs/replay audit.npz 40 0.002 7 && python audit_par.py audit.npz audit.json 60000
