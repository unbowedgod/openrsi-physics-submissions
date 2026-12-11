# P34 adversarial referee report: "no line holds exactly five bodies" (8 equal masses)

> **Status in this package (added 2026-12-11, after the report).** Finding 1 is fixed: `bb5.py` now returns +inf when a
> pair-term denominator underflows, `frange` asserts lo <= hi, and R3 was rerun (`submission/runs/replay_fix`) with
> identical counts in all 4,378 chunks (0 unresolved, 36,128 Krawczyk-cube leaves). Findings 2-4 (novelty and credit,
> the 50 distinct embeddings, the stale docstring) are addressed in `README.md` and `issue_draft.md`. Paths below that
> start with `work/P34/` or `redteam/` refer to the referee's working folder, which is not part of this package.
> The report text below is unchanged.

Referee: Claude (Opus 5.5), red-team sub-agent. Date: 2026-12-11 (ET). Package read: `submissions/P34/` (all 41
SHA256SUMS entries match). The package was not modified. All computation ran from a scratch copy on at most 2 cores
and under 1.5 GB. The full 99.3M-box search was not rerun. My scripts and results are in `work/P34/redteam/`.

## Verdict: GAP FOUND (fixable), and minor

The mathematics holds up. The reduction, the #79 radius bound, the symmetry step, the Krawczyk cubes and every
sampled leaf survived independent checks. The one real defect is a latent unsound branch in the pair-term upper
bound (finding 1). I can show the branch returns a wrong bound, and I can argue (and checked on 3.17M replayed boxes)
that the run never reaches it. The written soundness argument does not cover it, though. It closes with a 2-line
guard plus a rerun of R3 (about 1.8 CPU-h), or with the invariant lemma below added to the README. Novelty needs
re-framing (finding 2): part of Theorems A and B already follows from published and accepted results.

## Findings, most serious first

### 1. Latent unsound branch in `fmax`/`hpt_hi` under underflow (soundness, fixable)

`submission/code/bb5.py:87` returns `up(C233_UP / dn(B0 * B0))`. When the smallest |b| of the rectangle satisfies
B0 < ~1e-150, `B0*B0` underflows to 0, `dn(0) = -1e-300`, and the "upper bound" becomes hugely negative.
`hpt_hi` (`bb5.py:59-65`) has the same failure: `s_lo` and `den` can go ≤ 0 or NaN for a, B < ~1e-150.
Demonstrated with the package's own compiled functions:

| call | returned | true value |
|---|---|---|
| `fmax(0, 1, 1e-200, 2e-200)` | **−3.85e299** | ≈ +3.8e399 (sup is +∞ in double) |
| `frange(0, 1, 1e-200, 2e-200)` | **(−0.0, −3.85e299)**, an inverted interval | contains positive values |
| `fmax(1e-200, 1, −1e-300, 1e-300)` | NaN | 1e400 |

A negative upper bound on a pair term can wrongly exclude a box. So the README claim (Method §2, and `bb5.py:23-25`)
that every enclosure is a valid directed bound is false for such inputs.

**Why it almost certainly never fired.** The input needs a pair-difference interval with an endpoint in (0, ~1e-150).
Box endpoints come from bisection midpoints of intervals at least 1e-9 wide, which are 0 or at least ~1e-17, and
from contraction sums. Contraction sums are either regular (≥ ~1e-34 when nonzero) or tiny values made only by the
1e-300 nudges. Every nudge points outward, so a tiny lower end is ≤ 0 and a tiny upper end is ≥ 0. Then
`dn(lo_j − hi_i)` cannot be a tiny positive number, nor `up(hi_j − lo_i)` a tiny negative one.
Empirical check (`redteam/scan_tiny.py`): 13 chunks, 3,167,061 boxes, including three Krawczyk-neighbourhood chunks.
Smallest positive pair-gap endpoint seen: **3.9e-20**. Smallest nonzero box endpoint: 2.2e-16. Both are about 130
orders of magnitude above the danger zone.
**Fix:** in `fmax`, return INF if `B0 < 1e-140`. In `hpt_hi`, return INF if `s_lo <= 0` or `den <= 0` or a result
is not finite. Then rerun R3, or state the invariant as a lemma. (`imul` uses `min`/`max`, which can silently drop a
NaN. It is unreachable for the same reason; the same guard covers it.)

### 2. Novelty and attribution: part of A and B is already known (presentation, must fix before posting)

- **7 + 1 is published.** D. L. Ferrario, *Central configurations and mutual differences*, SIGMA 13 (2017) 021,
  arXiv:1608.00480, **Corollary 4.4**: "For n ≥ 4, d ≥ 2 and α > 0, if n − 1 of the bodies in the central
  configuration are collinear, then all of them are." It holds for any masses. I read this in the PDF.
- **6 + 2 forces a reflection** (#157). **#175** (checker-accepted) accounts for all 18 CCs with any nonidentity
  symmetry; none of them has exactly 5 bodies on a line, and only class 0 and class 2 have 6 or more. Together:
  - the "≥ 6 on a line" part of Theorem B already follows from Ferrario + #157 + #175;
  - Theorem A for symmetric CCs already follows from #175.
- **What is genuinely new** is the asymmetric case: no asymmetric CC of 8 equal masses has exactly 5 bodies on a line.
  That is the case #157 left open, so Corollary C (≤ 4 bodies on any line for a 21st class) is new and useful.
- **Literature search** (Moeckel's CC notes, Moczurad–Zgliczyński 2019 full text, Doicu–Zhao–Doicu 2022, Ferrario
  2002 and 2017, Drory 2024, plus web searches): nothing proves "exactly 5 (n−3) collinear is impossible" for n = 8.
  The numerical lists (Ferrario, Moeckel, Doicu et al.) contain no such class, but that is evidence, not proof.
  Novelty of the asymmetric case is plausible, not certain: my search was a few targeted queries, not a full review.
- **Fix:** README lines 22-27 and 91 and the issue draft "Result" should cite Ferrario Cor. 4.4 for 7 + 1. They should
  say the symmetric and ≥ 6 cases follow from #157 + #175, and present the asymmetric exactly-5 exclusion as the new
  content. The current wording "independent proof of #157's consequences" undersells the overlap with #175.

### 3. "100 embeddings / 100 cubes" are 50 distinct ones, each listed twice (cosmetic)

`embed.py:46` adds each ≥ 6-body line in both orientations, because `sorted(..., key=q@d)` depends on the pair (i, j).
As a result 50 cube pairs coincide (minimum sup-distance between embeddings 2.5e-16). The count is 40 for class 0 and
10 for class 2, which matches my hand count: of the 56 five-subsets of the collinear CC, 24 have x1+x5 = 0 and
16 have x1+x5 > 0; class 2 gives (4 + 1) subsets × 2 tie orders = 10. Harmless for soundness. Fix the counts
(README §3, check_output, issue draft).

### 4. Stale docstring (cosmetic)

`bb5.py:14-15` says each operation is "pushed one ulp outward with nextafter". The code pushes by |x|·2⁻⁵¹ + 1e-300
(`bb5.py:27-32`). The README describes the code correctly.

### 5. Imported radius bound #79 (dependency, checked)

I read #79's proof (`work/P34/prior/dtitov_README.md`) line by line: the cut identity, U_i ≤ H_i(U), the positive gap
at the extremal index, monotonicity of H_i in the other prefixes (h' = −2s⁻³ is increasing), the interpolation path
and the homogeneity giving κ³ ≤ 1. **I found no gap.** Its normalisation (q_a = Σ (q_a − q_b)/r³, unit masses,
c = 0) is exactly the P34 system with λ = 1, and the bound is translation-invariant as used (|q_i − c| ≤ R). I
recomputed the collinear outer coordinate: 2.4758202767526282… < RMAX = 2.4758202767527. It is still unrefereed;
#168 and #175 rely on the same lemma.

## The five requested checks

### 1. Reduction (exhaustive? yes)

Rotation puts the line on the x-axis. Translation along the line gives c_x = 0. Equal masses let the 5 line bodies
and the 3 off bodies be relabelled in order. Reflection y → −y gives c_y ≥ 0; x → −x maps x1+x5 to −(x1+x5) after
relabelling and keeps c_x = 0. The two reflections commute and act on disjoint coordinates. Scaling gives λ = 1. The
radius bound gives x, u ∈ [−R, R]; c_y ≤ R (line bodies sit at y = 0) gives v ∈ [c_y − R, c_y + R] ⊂ [−R, 2R], which
is `initial_box()`. A line with 6 or more bodies is covered because v_a = 0 is allowed. Collisions are excluded only
through cluster tests that hold at any collision-free CC.

`driver.make_chunks` drops only boxes that contraction proves empty. I regenerated `chunks.npy` for both R1 and R3:
both are **bit-identical**. In `results.jsonl` every chunk appears exactly once, with no aborts, no unresolved boxes,
and the per-chunk tree identity boxes = 2·internal + 1. Replaying 12 chunks (1.58M boxes) with the package
primitives in my own Python loop reproduced the logged stats **exactly**.

### 2. Symmetry argument (correct)

- I checked from the cube files myself that every cube in `kboxes_sym.npy` is exactly invariant under
  T(z) = (x, Pu, −Pv), with P the identity for class 0 and the swap of the mirror pair for class 2.
- T maps zeros of the full 16-equation system to zeros (equal masses make F permutation-equivariant, and y → −y is
  an isometry), and it preserves the gauge row Σx + Σu.
- Argument: if z is a CC in cube Z, then Tz is also in Z and solves the square subsystem H, so Tz = z by uniqueness.
  This needs neither T-equivariance of the chosen rows nor the inequality gauges.
- A fixed point has v = 0 for class 0, and for class 2 the unpaired off body has v = 0. Either way there are at least
  6 bodies on the line.
- `kboxes.npy` (R1) lies inside `kboxes_sym.npy` index by index.

### 3. Interval code

- **Rounding:** the |x|·2⁻⁵¹ + 1e-300 nudge after a round-to-nearest op is a valid directed bound for normal and
  subnormal results, also under FMA contraction. The exception is finding 1.
- **Pair ranges:** f(a, b) = a/(a² + b²)^{3/2} decreases in |b| for a > 0; in a it peaks at a* = B0/√2 with value
  2/(3√3 B0²); for a < 0 the maximum sits at the largest |b| and an endpoint in a. Signs, the a ↔ b swap for the
  y-component and the antisymmetry px[j,i] = −px[i,j] are right.
- **Exclusion inequalities:** the cluster sums drop intra-cluster pairs, which is valid because those terms cancel.
  For the cluster identity I re-derived I_C = U_C + F_C with F_C = −Σ_{i∈C, j∉C}(px·w_x + py·w_y), and the test
  inf(U_C + F_C) > sup(I_C) has the right direction. Scratch entries for colliding pairs are stale but never read.
- **Krawczyk:** strict interior containment, any float preconditioner, point centre in the cube, and the gauge row is
  among the 11 rows of all 100 cubes. `dx*dx` on intervals containing 0 only widens the enclosure and stays sound.
- **My own re-proofs** (`redteam/indep.py`; mpmath.iv only, imports no package code; natural interval extensions
  instead of the package's monotone ranges; my own contraction, cluster sums and virial identity; re-proves the box
  as popped, before contraction): **408 of 408 sampled leaves re-proved, 0 failures.** 16,064 sub-boxes, 126 CPU-s,
  at most 943 sub-boxes for one leaf. Per verdict: 64 each of contraction, x-single, x-cluster, y-single, y-cluster
  and identity, plus 24 Krawczyk-cube leaves (12 in class-0 cubes, 12 in class-2 cubes).
  Sample: 10 random chunks of replay_sym (seeded), and the two smallest Krawczyk-neighbourhood chunks (60 and 1244),
  whose other leaves lie next to true solutions.
- **My own Krawczyk** (`redteam/indep_krawczyk11.py`; 11 variables with the gauge as an equation, my own Jacobian
  code checked against finite differences, my own row choice): **100 of 100 cubes verified.** Minimum margin 1.2e-4;
  ‖I − CJ(Z)‖∞ ≤ 0.59 everywhere, which also proves uniqueness directly. A variant that eliminates x1
  (`indep_krawczyk.py`) verifies only 40 of 100 at this radius, because eliminating x1 widens it sevenfold; it passes
  at radius 3e-5. That is a weakness of my variant, not of the cubes. It also confirmed T-invariance of all 100.

### 4. Issue #79 radius bound

Sound to my reading, and the hypotheses and normalisation match how P34 uses it. See finding 5.

### 5. Novelty

See finding 2. Prior issues: #37 and #87 were rejected as known re-certifications. #94, #157, #168 and #175 were
accepted at "Checker-accepted". #157 explicitly leaves the eight-equal-mass sharpness open.

## Not verified

- The full 99.3M-box tree. I re-proved a sample of 408 leaves, as the package's own audit did with 406.
- Theorem B existence (`exist_embed.py`). I read the reduced systems and they are right: the omitted equations
  vanish on the subspace by symmetry and Σ F_x = 0. I did not re-run it. Class 2's existence is independently
  certified by the official checker in #37.
- The machine code Numba produced, e.g. whether FMA was used. The nudge covers FMA anyway.
- Exhaustive novelty: no search of Albouy's papers or of the citations of Moczurad–Zgliczyński.

## Reproduce the referee checks (from `work/P34/redteam/`, uses `../code` and `../runs`)

    python sample_leaves.py rand.npz 230,320,737,930,1357,1361,2325,2347,2378,2643 4 7
    python sample_leaves.py kraw.npz 60,1244 12 8
    python indep.py rand.npz rand_res.json 50000 ; python indep.py kraw.npz kraw_res.json 50000
    python indep_krawczyk11.py ; python indep_krawczyk.py
    python scan_tiny.py 60,1244,2378,737,2325,1361,230,320,930,1357,2347,2643,836
