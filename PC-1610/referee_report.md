# PC-1610 adversarial referee report (2026-12-11)

Package: this PC-1610 package as reviewed (SHA256SUMS verified, unmodified). Referee evaluator: the referee's own code (not included; nothing shared with the package).

Copy note: line references (README.md:7, issue_draft.md:5 etc.) are to the package before the framing fix. The fixes are recorded in log.md (R4).

## Verdict: GAP FOUND (fixable)

The mathematics and the certification are **sound**. My independent recomputation matches the Arb value to 22 digits. Two problems remain:

1. **Novelty framing is wrong.** This is the most serious issue.
2. **The 65,536-shell file is unlikely to be accepted by the official checker.**

Neither problem affects the certified inequality Λ₂/A₃ ≥ 1.7013638542824576.

---

## 1. Most serious issue: a public certified value for the same constant is omitted (+1.149e-6 is the wrong headline)

Where: `README.md:7`, `issue_draft.md:5` and `issue_draft.md:13-19` (sources). The same omission is in `log.md:18` ("No later PC-1610 issue").

On 2026-12-03, before #196 and #201, issue **#139** (B. Irwin, bench "Problem 35" = task `lieb-oxford-finite-n`, same tracker) was posted. Its N = 2 cell was certified by that task's official checker: **C(2) ≥ 1.256557187946811**, with enclosure upper end 1.2565571879474315. The verdict is posted by the intake bot in the #139 thread. The witness is public: `BenedictIrwin/openphysics-lieb-oxford@a2e4b614d381/submission/N2.json`. It is a 20,000-segment piecewise-linear quantile with the same antipodal coupling.

The two problems use the same constant:
- The bench task says "λ of arXiv:1508.01715 equals C/A3". Its N = 2 cell has (D − E_ee)/I with D = Hartree energy 1.65894 = D_catalog/2.
- So C(2) = Λ₂ of PC-1610.

Converted with A₃ = 0.738558766382022405884:

| value | Λ₂/A₃ |
|---|---|
| #201 record (PC-1610 tracker) | 1.70136270526712 |
| alt_1024 fallback (certified) | 1.70136271524719 |
| **#139 N=2 cell (official bench checker, lower end)** | **1.70136385233406** |
| this package, 65,536 shells (Arb) | 1.70136385428246 |

- Gain of the 65,536-shell witness over the best public certified value is **+1.95e-9** (1.44e-9 unnormalized), not +1.149e-6. The +1.149e-6 is only relative to the PC-1610 tracker record.
- The **1024-shell fallback is 1.137e-6 below #139**. Posting it as "improvement of the published record" would be misleading unless it is worded as "exceeds the PC-1610 checker record #201".

I checked #139's N=2 file with my own formulas (closed-form U, J and W for a piecewise-linear quantile, float64): C = 1.256557187946675, λ = 1.70136385233388. That is within 1.4e-13 of the checker's enclosure, so the 1.95e-9 ordering is robust. Status of #139: labels `checker-passed`, `needs-changes`. The maintainers questioned the source-cutoff history, not the numbers.

**Fix:**
- Cite #139 in README, issue draft and log.
- State both gains: +1.149e-6 over the PC-1610 record (#201) and +1.95e-9 over the best public certified Λ₂ (#139, Problem 35).
- Say plainly that both witnesses sit at the radial-antipodal ceiling (≈ 1.7013638545 by the package's Richardson estimate). This class is now saturated at the 1e-9 level.

## 2. Functional and inequality direction: correct

Sources opened: the catalog entry PC-001610, arXiv:1508.01715 HTML, issues #196 and #201.

- **Constant.** Λ₂ = sup_ρ [D(ρ)/2 − W₂(ρ)] / ∫ρ^{4/3}. Here D = ∬ρρ/|x−y|, and W₂ is the minimum over symmetric 2-point laws with marginal ρ/2. This is the indirect/SCE (strictly-correlated, multimarginal OT) energy. ρ ≥ 0 in L¹∩L^{4/3} with mass 2.
- **Normalization.** A₃ = (3/4)(3/π)^{1/3} (the LDA exchange constant). Λ₂/A₃ is SVG's λ̄₃(2). SVG 2016 gives λ̄₃(2) > 1.701052 (arXiv HTML Eq. (66)). The catalog `checker_scope` restricts the checker to "a radial shell density and an antipodal quantile coupling".
- **The package's B.**
  - H = ∫₀² t/q(t) dt equals U = ∫N(r)/r dN = D/2. I re-derived this from ½∫ρφ.
  - J = Σ (3/4π)^{1/3} m_i (m_i/V_i)^{1/3} equals ∫ρ^{4/3} for uniform shells.
  - W = ∫₀¹ dt/(q(t)+q(2−t)) = ½∫dN/(r+f(r)) is the pair energy of T(x) = −f(|x|)x̂.
- **Direction.**
  - T is an involution: N(f(f(r))) = N(r), and N is strictly increasing because there are no empty shells.
  - T pushes ρ/2 to ρ/2, so (X, T X) is an admissible symmetric law and W ≥ W₂(ρ).
  - Hence B ≤ [D/2 − W₂]/(A₃∫ρ^{4/3}) ≤ Λ₂/A₃.
  - One trial density gives a valid lower bound. Neither optimality of the coupling nor stationarity of ρ is used.
- **Admissibility of the 65,536 file**, checked by my own loader with a duplicate-key guard:
  - top-level key `shells` only; 65,536 integer pairs;
  - radii strictly increasing, last radius 10¹²;
  - masses are integers ≥ 43 ticks (none zero) and sum to exactly 2·10¹²;
  - the density is radial, bounded and compactly supported, so it is in L¹∩L^{4/3}.

## 3. Certification (`code/certify.py`): rigorous

- **H.** Exact fmpq per shell (`certify.py:51-57`), converted to Arb balls. Rigorous.
- **J.** Arb cube roots (`:59-64`). Rigorous.
- **W.** One `acb.integral` per breakpoint piece; each piece has fixed shells i and j (`:97-125`).
  - In analytic mode the integrand returns NaN unless Re z₁ > 0 and Re z₂ > 0 on the whole ball (`:111`, `:120`). The principal cube roots are then holomorphic with Re > 0, so the denominator cannot vanish. The enclosure is valid whatever tolerance is used.
  - Branch point at t = 0: the substitution t = c u³ (`:106-115`) makes q_i(t) = (S_i c)^{1/3} u entire. The other root is guarded. Any pole makes the division non-finite, which forces subdivision.
  - Tail at t → 1 (the outer edge for the partner): q(2−t) stays near q(1) > 0, so there is nothing singular. The r → 1 end (f → 0) never appears, because the t-integral runs over [0, 1] only.
  - Every piece asserts that the imaginary part contains 0 (`:124`).
- **Result.** B = 1.701363854282457603962 ± 3.5e-33 at 128 bits and ± 5.5e-70 at 256 bits. The printed "± 2.59e-25" is only the decimal display. `rad()` gives 3.46e-33.
- **Stationarity** is not used anywhere in the certificate. That is correct, since none is needed.
- **R2 (`code/r2_check.py`)** is also rigorous. The composite trapezoid remainder (b−a)h²/12·max|g''| is correct. The [0, c·2⁻⁶⁰] bracket bounds the two monotone terms separately. Its interval [1.7013638540984, 1.7013638542825] lies above #201, and its lower end is also above #139 (by 1.76e-9).

Nit: the titles in `issue_draft.md:1` and README call the 65,536-shell density "stationary". It is a discretization of a numerically stationary continuum profile. Suggest "built from a stationary radial profile". The same wording fix was applied to PC-1325.

## 4. Independent recomputation (different route)

My route:
- U via the electrostatic potential: ½Σ∫φ dN, with the potential of the own shell's outer part and of the outer shells added explicitly.
- W in the radial coordinate over the inner electron only: ∫₀^{r_m} dN/(r+f(r)) with N(r_m) = 1. There f ≥ r_m, so there is no endpoint singularity.
- mpmath Gauss–Legendre per piece at two degrees, plus a float64 GL-24 version.

| file | referee mpmath | Δ(two GL degrees) in W | referee float64 | package Arb |
|---|---|---|---|---|
| alt_1024 | 1.701362715247194641654 (dps 30) | 3e-28 | 1.7013627152471946 | 1.701362715247194641654301 |
| #201 Titov (sha 8f6526a2…) | 1.701362712892600644362 (dps 30) | 2e-26 | 1.7013627128925985 | 1.70136271289260064 |
| #196 Chen (sha e1b6bf88…) | — | — | 1.7013605431235819 | 1.70136054312358192 |
| 65,536 witness | 1.701363854282457603962 (dps 25, 63 s) | 0 | 1.7013638542824532 | 1.701363854282457603962148 |
| #139 N=2 (quantile format) | — | — | 1.7013638523338792 | (checker: 1.70136385233406 lower end) |

- The #201 and #196 values lie inside their official checker intervals: [1.70136270526712, 1.7013627166587932] and [1.7013605406392474, 1.7013605443657414].
- **Ordering confirmed:** 65,536 witness (1.7013638542825) > #139 (1.7013638523341) > alt_1024 (1.7013627152472) > #201 true trial (1.7013627128926) > #201 recorded score (1.70136270526712) > #196.
- Arithmetic in the package checks out: +1.14901534e-6 vs #201; fallback +9.98e-9 vs recorded score and +2.35e-9 vs #201's true trial value; Λ₂ ≥ 1.25655718938581 (truncated correctly).

## 5. Shell cap: likely 1024, so the 65,536 file is likely rejected

There is no public written cap:
- The catalog (`checker_scope`, statement) gives no shell limit.
- `tasks.json` has no PC-1610 task. Its `lieb-oxford-finite-n` task is a different checker that accepts at least 20,000 segments (Irwin's file), and it says that a "limits" violation invalidates a submission.
- #196 and #201 do not state a limit.
- The HF package (`OpenPhysics-Bench/physics-commons-tasks/tasks/PC-001610`) lists `environment/task/task.md` (8,150 B), `tests/verifier/check.py` (9,971 B), `problem.yaml` and `records.json`. All return HTTP 401 for us. The red-team folder names include `borderline_quadrature` and others, but none about shell count.

The circumstantial evidence is strong:
- Titov's `generate.py` hard-codes `--shells ... choices=range(1,1025)`.
- His own trace (`codex-tools.jsonl`, 2026-12-04T16:06) prints "radial continuum estimate, not certified … 1.7013638595389786" **before** he ran the checker on 64 to 1024 shells. He then submitted 1024 shells and gave up about 1.1e-6. That only makes sense under a cap.
- Chen's `solve.py` also hard-codes `N_SHELLS = 1024`.
- The 1.56 MB file size may also exceed a size limit.

**Assessment:**
- The 65,536-shell file is **unlikely to be accepted** by the official checker.
- The `alt_1024` file is checker-format. If the checker's error for it is similar to #201's (lower end 7.6e-9 below the true value), its checker score would be about 1.7013627076. That is above 1.70136270526712 by only about 2e-9, so acceptance is plausible but thin.
- join.txt says HF access is "one click, approved automatically". The user should request it and run `tests/verifier/check.py` on both files before posting. That settles both the cap and the margin.

## 6. Novelty: literature and tracker

- **Tracker.** I searched the GitHub API for "1610", "Lieb-Oxford", "Lieb Oxford" and "Problem 35" in OpenRSI-Foundation/physics-commons, as of 2026-12-11 09:51Z.
  - PC-1610 issues: only #196 and #201.
  - #139 (Problem 35) has the stronger-than-#201 N=2 value discussed in §1.
  - #247 and #151 are PC-591 upper bounds on C_LO, which are irrelevant to a lower bound on Λ₂.
  - Nothing above 1.70136385428 was found.
- **Literature.**
  - SVG 2016 (arXiv:1508.01715): λ̄₃(2) > 1.701052 (Eq. 66), with Table 1 values 1.498 (droplet) and 1.638 (1−r), which the package reproduces.
  - Seidl–Benyahia–Kooi–Gori-Giorgi 2022 (arXiv:2202.10800, per the tasks.json record table): C(2) ≥ 1.256327.
  - A web search for later two-electron values found nothing higher.
  - The #201 verification report in the catalog mentions November 2026 "Yang" preprints with an eight-cell value ≈ 1.034601 unnormalized, far below. I did not open those preprints.
- **Conclusion.** The 65,536-shell value appears to be the best public certified value, but only by 1.95e-9 over #139.

## Requested fixes before any posting

1. Cite #139 and restate the gains (§1). Do not call alt_1024 a record without the "#201 / PC-1610 checker" qualifier.
2. Request HF access and run the official checker on `submission/` and on `alt_1024/`. Report the verdicts.
3. Wording: "built from a stationary profile" instead of "stationary density"; add SVG's Eq. (66) to the 1.701052 citation.

## Sources opened

- https://openrsi.foundation/openrsi-physics/data/commons_founding.json (PC-001610 entry)
- https://openrsi.foundation/openrsi-physics/data/tasks.json (`lieb-oxford-finite-n`)
- https://openrsi.foundation/openrsi-physics/data/runs.json
- https://openrsi.foundation/openrsi-physics/join.txt
- GitHub API, issues #196, #201 and #139 with comments; issue search
- raw `problems/index.json` (physics-commons)
- https://github.com/DTitovAI/physics-commons-research/tree/c26cbc68c7cfd9bd281bc4fba71cea5e7eaf2d6d/pc-1610 (README, generate.py, log.md, shells.json) and trace/codex-tools.jsonl, trace/README.md at df34ddd2
- https://github.com/bochencs/pc1610-lieb-oxford-bound at d8aff53d (README, solve.py, shells.json, trace/trajectory.jsonl)
- https://github.com/BenedictIrwin/openphysics-lieb-oxford at a2e4b614d381 (README, log.md, check_output.txt, submission/N2.json)
- HF API tree of `OpenPhysics-Bench/physics-commons-tasks/tasks/PC-001610` (file contents: 401)
- https://arxiv.org/html/1508.01715
