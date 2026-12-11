> Copied into the PC-1325-v2 package on 2026-12-11. This report reviews **v1** (degree 30, L = 0.80123721...), so its
> file names and line numbers refer to the v1 package. Paths starting `work/PC-1325/` are the solver's working folder,
> which is not part of the package. Its checker `redteam_check.py` is included here as `submission/referee_check.py`,
> adapted only for the degree, and its rerun on the degree-60 certificate is in `referee_recheck_output.txt` (PASS).
> The wording fixes in section 6 are applied to v2's README.md, issue_draft.md and log.md, with the numbers re-derived
> for the degree-60 certificate. The report text below is unchanged.

# PC-1325 red-team referee report

Referee run: 2026-12-11, finished 03:45 ET. Claude (Opus 5.5) in T3 Code, acting as the adversarial reviewer. No Codex or GPT was used.
Limits kept: one process at a time on one core, under 1.5 GB; no process was stopped; nothing was posted.
The package was not modified (`sha256sum -c SHA256SUMS` passes on all 14 files). One of my scripts imported
`certify.py`, which left a `submission/__pycache__/` folder at 03:36 ET. I deleted it and checked again: no extra
files remain, and every checksum still passes.

**Verdict: SOUND.** The certificate proves B >= L = 0.80123721233160314258385079887668... for every stationary
unit-intensity point process in R^3 with finite second moments. I found no gap in the bound principle, the
admissibility conditions, the exact checker or the arithmetic. The issues found are wording errors in the write-up
(section 6). None of them affects the result.

---

## 1. Bound principle (checked against #327 and the papers it cites)

Sources opened:
- Issue #327 and all 5 comments, via `api.github.com/repos/OpenRSI-Foundation/physics-commons/issues/327[/comments]`.
  The last maintainer comment (2026-12-11 05:47 UTC = 00:47 ET) says expert review of #327 starts December 12.
- #327's materials at the pinned commit `f58bd20…/PC-1325` (`proof.md`, `verify.py`, `certificate.json`,
  `verification_output.txt`, `higher_degree_results.json`). They are byte-identical to `work/PC-1325/ref/`.
- Torquato & Stillinger, arXiv:cond-mat/0311532 (PRE 68, 041113): eqs. (58)-(65), Table IV, notes [32] and [46].
- Torquato, arXiv:1801.06924 (Phys. Rep. 745), the section on Λ and the Epstein zeta function.
- Björklund & Byléhn, arXiv:2405.12737 (the arXiv version of the Math. Ann. paper #327 cites): Thm 4.1, Lemma 4.3.
- Luo & Wei, arXiv:2609.17356, abstract page.
- Catalog `commons_founding.json`, entry `PC-001325`.

**Definition of B.** The catalog defines B as the limit as T → ∞ of the average of V(R)/R² over 1 <= R <= T, at unit
density. #327 §1 uses the same definition. The normalization also matches Torquato–Stillinger: their Table IV value
Λ/φ^{2/3} = 1.24476 for BCC, multiplied by (π/6)^{2/3}, gives 0.808633. That agrees with B_BCC = 0.8086510 to the
accuracy of their β → 0⁺ extrapolation. Converted the same way, FCC is 0.80913, HCP 0.80924 and SC 0.83750. All
are above L, so no known pattern contradicts the bound.

**Chain of inequalities** (I re-derived each step):
1. Björklund–Byléhn Thm 4.1 and Lemma 4.3: the covariance (autocorrelation) measure η, which includes δ_0, has a
   Fourier transform that is a positive tempered measure ν. Var N(R) = ∫ |1̂_{B_R}|² dν holds for bounded,
   boundedly supported functions, ball indicators included.
2. |1̂_{B_R}(k)|²/R² = 16π² k⁻⁴ (sin(kR)/(kR) − cos kR)². Its radius average tends to 8π²/k⁴. An atom of ν at 0
   would make B infinite. **By Fatou alone, 8π² ∫_{k>0} k⁻⁴ dν <= B.** The lower bound needs only this direction,
   so #327's dominated-convergence equality (2) is not needed for the claim.
3. Admissibility of f: continuous, compactly supported, even (radial), f >= 0, f̂(k) <= 8π²/k⁴ for k ≠ 0, and
   |f̂| = O(k⁻⁴). Then ∫ f̂ dν converges, ∫ f̂ dν <= B, and mollifying f gives ∫ f̂ dν = ∫ f dη. Since
   η − δ_0 + dx >= 0, this yields B >= f(0) − ∫ f. Each step checks.
4. The family f = −π Σ c_j E|x + aX_{2j}|. In 3D, Δ²(−π|x|) = 8π²δ, so f̂ = 8π² k⁻⁴ F(sinc²(ak)).
   - With F(1) = F'(1) = 0 and E|X_n|² = n, f vanishes for |x| >= 2Ja.
   - Since sinc² takes every value in [0,1], the condition F <= 1 on [0,1] is exactly equivalent to the Fourier
     constraint.
   - Values at zero: f̂(0) = (4π²a⁴/9)F''(1) = (8π²a⁴/9)C and f(0) = πaA.
5. Closed form (9). I re-derived it: with ρ_W(w) = −2w p_n'(w) (Archimedes), integration by parts gives
   H_n(r) = 6 E[(S_n − r)_+²], where S_n is a sum of n independent U[−1,1]. The Irwin–Hall density then gives (9).
   The formula is correct.

**Scope caveat, inherited from #327 and not new.** The catalog asks about patterns "including quasiperiodic and
disordered ones". The proof covers stationary processes, and deterministic patterns only through an associated
stationary process. #327 §1 says so, and the package README and issue draft keep the word "stationary". One
exception: the draft *title* says "BCC can be beaten by less than 0.917%" without "stationary". Add the word.

## 2. Exact check (`submission/certify.py`)

I read the whole file line by line and reran it: PASS, 6.5 s. Its output is identical to `check_output.txt`.

- **Fourier side** (`certify.py:68-77`): asserts β_J = β_{J−1} = 0, which is exactly F(1) = F'(1) = 0. It then
  degree-elevates to D = 60 using the correct formula and asserts every coefficient <= 1 in exact fmpq. That covers
  all u in [0,1], including u → 0, which is k → ∞, the large-argument tail.
- **Real space** (`certify.py:87-110`): builds G on each piece [2m, 2m+2] as a suffix sum over knots κ >= 2m+2.
  The index map p = l − κ/2 and the constant k_l = 6/(2^{n−1}(n+2)!) are right. `check_piece`
  (`certify.py:43-57`) tests Bernstein coefficients on [lo, hi] and bisects to depth 12. If any piece is still
  undecided or negative at an endpoint, PASS is false. These are interval checks with no sampling.
- I verified the python-flint semantics this code relies on: `fmpq_poly(p)(fmpq_poly(q))` is composition, and
  `.coeffs()` lists coefficients from the lowest degree up. The integer Bernstein formula Σ P_i C(D−i, k−i) equals
  C(D,k)·b_k, so it has the right sign.
- **No special-casing.** The certifier ignores the `l0` field and the cutting-plane history. The final certificate
  passes every check on its own merits. The "remove negative stretches" loop (`adapt3.py`) is only a search
  heuristic, so its soundness does not matter.
- **Limits.** For r >= 2J, f = 0 exactly; this follows from F(1) = F'(1) = 0 and is not a numerical claim. At r = 0,
  G(0) = Σ 2l c_l = 2F'(1) = 0, f(0) = πaA = 1.06522 > 0, and G'(0) = 3A, which I checked exactly. At k = 0, f̂(0)
  comes from C.
- **Bound** (`certify.py:115-125`): A uses formula (10) with M_2 = 4/3 and M_4 = 28/15, checked. C = Σ C(l,2) c_l.
  L is computed in arb balls at 256 bits. Result: [0.801237212331603142583850798877 ± 3.2e-31].

## 3. Independent recomputation (`work/PC-1325/redteam_check.py` and `redteam_inversion.py`)

My checker uses different code and different methods: Python Fractions and sympy, no python-flint. Output is in
`redteam_check_output.txt` (95 s) and `redteam_inversion_output.txt`.

| Check | Method (different from the package) | Result |
|---|---|---|
| F(1), F'(1) | own Bernstein→monomial conversion, exact | 0, 0 |
| F <= 1 on [0,1] | **exact real-root isolation** of 1 − F (sympy continued fractions), not degree elevation | no roots in [0,1], so F < 1 strictly; max F = F(0) = 1 − 3.8e-10 |
| G >= 0 on [0,60] | each piece G(2m+t) **built directly in t** (no composition, no suffix sums), then exact root isolation and sign tests on every gap | all 30 pieces pass. The only roots are t = 0 on piece 0 (simple, r = 0) and t = 2 on piece 29 (order 62, r = 60) |
| formula (9) and (10) | exact identities for n = 2..60: H_n(0) = n, H_n'(0) = −3M_n, ∫ s H_n = E W⁴/20 = (5n² − 2n)/60 | all pass |
| real-space versus Fourier at k = 0 | exact: ∫₀⁶⁰ s G(s) ds = 2C/3 (real-space ∫f equals f̂(0)) | pass |
| C³ continuity at the 29 knots | exact | pass |
| L | Fractions for A and C, then mpmath at 60 digits | **0.8012372123316031425838507988766818545489**, matches |
| f(0) from the Fourier side | float64, Bernstein form, Gauss–Legendre on 4000 half-periods | 1.0652202954358232 vs πaA = 1.065220295435825 |
| dense grid | 120,030 points at 450 digits, each per-piece minimum re-evaluated exactly | every exact minimum >= 0 (piece 29 at s = 60 is exactly 0) |
| closed form vs Fourier inversion where f is smallest | float64 radial inversion at s = 4.818 … 23.523, where f falls from 6e-7 to 5e-13 | absolute agreement 5e-14 to 2e-15, the same sign everywhere |
| B_BCC | **Jacobi theta functions** for D3, with the modular transform for small t and mpmath quadrature (not erfc Ewald sums) | 0.808651027571879, matching R2's 0.8086510275718787 |

Two numerical notes. First, a 120-digit grid shows f = −7e−198 at s = 59.994, which is pure cancellation in the
expanded (2−t)⁶² terms. At 450 digits and in exact arithmetic the value is positive. This is why the package's
exact Bernstein check, not a float grid, is the right proof. Second, the test function is extremely thin in the
tail (f ≈ 1e−15 near s = 28 and 1e−55 at s = 52). Positivity there holds only because it was certified exactly.

**BCC side.** I reran #327's `verify.py` on a scratch copy: all exact assertions pass, with certified
U = 0.8086510306001764 < 0.80865104. The true B_BCC = 0.80865102757 (theta quadrature and R2 agree). Margins:
L/U = 0.99083185787, so the gap to BCC is at most 1 − L/U = 0.0091681. The claims "L/B_BCC > 0.99083" and "beats
BCC by less than 0.917%" both hold.

## 4. Novelty

- **Tracker.** I searched the GitHub search API, repo OpenRSI-Foundation/physics-commons, issues and PRs, for
  `PC-1325`, `1325`, `"number variance"`, `hyperuniform`, `BCC`, `spherical`, `Epstein` and
  `"variance coefficient"` (latest issue #496, 2026-12-11). The only PC-1325 issue is #327. No other issue states a
  lower bound on B: #399 is Problem 69, a different question, and #460 is PC-6508. The catalog snapshot (generated
  2026-12-04) predates #327 and lists no community record for PC-1325.
- **Literature.**
  - Torquato–Stillinger 2003 gives no universal lower bound on Λ (or B). Its eq. (60) bounds σ²(R) at small R and
    goes negative at large R. Note [46] leaves global BCC minimality open.
  - The 2018 review says the same: BCC "appears" minimal, it is a local minimum among Bravais lattices, and there
    is "no proof that BCC is a global minimizer".
  - Luo–Wei prove that FCC minimizes E(L,s) for s > 3/2 among unit lattices. Since B_lattice = E(L*,2)/(2π²), this
    makes BCC optimal among Bravais lattices only, and gives no bound for general processes.
  - Two web searches (extended and standard) found no paper with an LP, test-function or other lower bound on B
    for all 3D processes. The hits were reviews and order-metric papers, which I did not open beyond the four
    above.
  - On this evidence, 0.80123721 improves the only known bound (#327, 0.8000524872), by 1.1847e-3.
- **Character of the advance.** This is incremental. It uses #327's principle, family and formulas, carried from
  degree 15 to 30 with a better LP. The README and issue draft credit #327 correctly. The bound still sits 0.92%
  below BCC, and the uncertified degree-40 and degree-60 values suggest the family is not exhausted.
- **Pending review of #327.** Since the bound principle is #327's, a flaw found in that review would carry over.
  I found none.

## 5. Attempts to break it that failed

- Wrong normalization of B (the factor 8π² against the catalog definition): normalization is consistent, including
  the Torquato–Stillinger cross-check.
- A Fourier condition checked only on samples: checked by degree elevation and by exact root isolation.
- Real-space sign checked only on samples: checked by Bernstein intervals and by exact root isolation.
- An error in the closed form (9): re-derived by hand, confirmed by exact moment identities, and confirmed by
  Fourier inversion at the near-zero points.
- Tail or support behaviour (G = 0 beyond 2J, the r = 0 limit, k → 0 and k → ∞): all handled exactly.
- An unsound loop or special-casing: the certifier is standalone.
- The ratio relies on #327's U: reran it and it passes. U is about 3e-9 above the true value.
- Rounding in arb: L is a rigorous ball of radius 3.2e-31.

## 6. Issues found (all wording; none affects validity)

1. `log.md:48` and `README.md:26` say the largest degree-60 Bernstein coefficient is "max = 1" ("exactly" in the
   log). The exact maximum, at k = 21, is 1 − 8.3e-31, and F < 1 strictly on [0,1]. The value 1.0 in
   `check_output.txt` is float rounding. Fix: "max = 1 − 8.3e-31".
2. `log.md:51` and `README.md:27` say there are "80 Bernstein polynomials … all nonnegative". In fact 55 accepted
   leaves are nonnegative, and the other 25 were parents with a negative coefficient that were bisected. Fix:
   "80 computed, 55 accepted leaves".
3. `issue_draft.md:4` says "improves the tracker record … by 1.19e-3". The gain is 1.1847e-3 over #327's actual
   value 0.8000524872, and 1.1872e-3 over the rounded 0.80005. Write "1.18e-3", or name which value is compared.
4. `log.md:76` calls 0.80865103060 the value #327 "displays as its value". In #327's `verification_output.txt`, it
   is the *certified upper bound* display (`certified_BCC_upper_bound_decimal_display`). The 3e-9 difference from
   the Ewald value is enclosure slack, not a disagreement.
5. `README.md:24` says "arb only encloses pi in the final number". arb also rounds A, C and a into balls. This is
   rigorous, but the sentence is inexact.
6. `issue_draft.md:1`, the title: add "stationary" (see the scope caveat in section 1).
7. Not an error: the "exact on [2(l0−1), 2J]" reparametrization is true but trivial in the final certificate, since
   c_27 = c_28 = c_29 = 0 and c_30 = 1e-6, so G = c_30·H_60 on [52, 60]. The certifier does not rely on it.

## Files

- `work/PC-1325/redteam_check.py` and `redteam_check_output.txt`: the independent exact and high-precision checker.
- `work/PC-1325/redteam_inversion.py` and `redteam_inversion_output.txt`: closed form against Fourier inversion at
  the near-zero points.
- Scratch (not kept): reruns of `certify.py` (PASS, 6.5 s) and #327's `verify.py` (all assertions pass, 13 s).
