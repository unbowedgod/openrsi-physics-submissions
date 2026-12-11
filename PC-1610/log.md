# PC-1610 log (two-particle Lieb–Oxford constant, lower bound)

## R0: sources and current record (2026-12-11)

- Catalog entry PC-001610 (commons_founding.json, saved here). Statement: for N=2,
  Λ_2 = sup_ρ [D(ρ)/2 − W_2(ρ)] / ∫ρ^{4/3}, with W_2 the minimum mean of |x1−x2|^{-1} over symmetric
  2-point laws with marginal ρ/2 (classical multimarginal OT = SCE). It equals the wavefunction version
  (fermions, any spin), since the infimum of ⟨Ψ|V_ee|Ψ⟩ over Ψ with density ρ is the OT value.
  Wanted side: LOWER bounds from explicit trial densities. Normalization used by checker and records: Λ_2/A_3,
  A_3 = (3/4)(3/π)^{1/3}.
- Opened sources: arXiv 2608.17155 (Rosenzweig, attainment, strict monotonicity in N), 1508.01715 (Seidl,
  Vučković, Gori-Giorgi 2016; λ[ρ] definition Eqs. (10)-(12), N=2 radial co-motion f(s)=N_e^{-1}(2−N_e(s))
  Eq. (A10), optimal for N=2 per their ref [23]; best value Λ_3(2) > 1.701052, Eq. (66); corrected 2026-12-11 from "Eq. (60)" after checking the arXiv HTML), 2203.12473
  (Lewin–Lieb–Seiringer, C_LO ≤ 1.58), 2607.11440 (Di Marino–Lelotte, compact support),
  github pkupkupku123/improvement-lieb-oxford-bound README (unrestricted C_LO ≤ 1.5342; not N=2 specific).
- Tracker (GitHub search API, repo physics-commons, "1610"): #196 (Bo Chen, 1024 shells,
  1.7013605406392474) and #201 (Denis Titov, adaptive 1024 shells, checker score 1.70136270526712,
  trial_upper 1.7013627166587932). Both Checker-accepted. No later PC-1610 issue as of 2026-12-11.
- Record = 1.70136270526712 (#201). Construction: stationary radial profile (EL fixed point from
  (1−r²)² for ρ^{1/3}, R=1), 1024 shells placed by monitor (r·y·|y'|)^{2/3}, floor 1e-3.
- Official verifier (HF dataset OpenPhysics-Bench/physics-commons-tasks, tasks/PC-001610/tests/verifier)
  is gated: the file listing is public, every file download returns 401. No HF token. Worked from the
  public descriptions in #196/#201 (shell format: integer ticks 1e-12, [r_tick, m_tick], r ≤ 10^12,
  masses sum 2·10^12; both submitters used exactly 1024 shells and Titov's generator caps at 1024).

## R1: functional and reproduction

Mass coordinate t∈[0,2], Q(t)=q(t)^3 piecewise linear for shells.
  H = D/2 = ∫_0^2 t Q^{-1/3} dt (closed form per shell), J = (3/4π)^{1/3} Σ m_i (m_i/V_i)^{1/3},
  W = ∫_0^1 dt/(q(t)+q(2−t)), B = (H−W)/(A_3 J).
bfloat.py (Gauss–Legendre 20 per breakpoint piece, t=c·u^3 at the origin):
  Titov shells: B = 1.701362712892615, inside checker enclosure [1.70136270526712, 1.7013627166587932].
  Chen shells:  B = 1.701360543123581, inside [1.7013605406392474, 1.7013605443657414].
  So the functional matches the official checker.

## R1: 1024 shells are saturated

- L-BFGS over all 2048 log-masses/log-volumes from Titov's file: 1.7013627146628 (+1.8e-9), ftol stop.
- Newton with exact autograd Hessian (newton.py): converges quadratically to 1.7013627152485;
  all 2046 non-gauge Hessian eigenvalues negative (strict local max), |g| 6e-15.
  Gain over Titov's trial value: +2.4e-9; over his certified lower endpoint: +1.0e-8.
- Why so small: loss decomposition (1024 vs 16384 shells, same profile) shows the B loss equals the
  Jensen second-order term of J exactly (dB/B = dJ/J = −6.68e-7; first-order H,W,J terms cancel by
  stationarity). Minimizing Σ_i Q'^{-7/3} Q''^2 h_i^3 at fixed K gives h ∝ w^{-1/3}, i.e. knot density
  per unit r ∝ (r y |y'|)^{2/3}: exactly Titov's monitor. So #201 is already asymptotically optimal.
- Continuum (radial) limit with this profile: K=1024 1.701362712893, 2048 1.701363569231,
  4096 1.701363783236, 8192 1.701363836713, 16384 1.701363850047 → ≈ 1.70136385 (Richardson).
  The ~1e-6 headroom needs more shells than 1024.

## R1: beyond 1024 shells (own EL solver, build.py)

- build.py: own fixed-point solver of the radial EL equation y=ρ^{1/3} ∝ ∫_r^1 [N/s² − 1/(s+f(s))²] ds on a
  uniform r-grid (n points, trapezoid, damping 1/2, converges in 239 its to 9e-15), shells by the
  monitor (r y |y'|)^{2/3} (floor 1e-3 of max), masses = continuum N(r) at the edges rounded on the
  cumulative 1e-12 scale. K=1024, n=32768 reproduces #201 to 7e-13 (1.7013627128933).
- K scan (float): n=65536: K=16384 1.7013638500995, K=65536 1.7013638541670;
  n=262144: K=16384 1.7013638501043, K=65536 1.7013638542825. Chosen: K=65536, n=262144, floor 1e-3
  (cand_k65536.json, 1.56 MB, SHA-256 39450f2d…3321). Smallest shell mass 43 ticks (outermost), no empty shells.

## Certification (certify.py, python-flint 0.9.0 Arb)

- H: exact rational per shell, summed as Arb balls. J: Arb cube roots. W: one acb.integral per breakpoint
  piece (65536 pieces), holomorphy checked by Re(arg)>0 on every ball, t=c·u^3 at the origin.
- Sanity: on the two checker-accepted files it returns Titov 1.70136271289260064 (inside his checker interval
  [1.70136270526712, 1.7013627166587932]) and Chen 1.70136054312358192 (inside
  [1.7013605406392474, 1.7013605443657414]). Literature (SVG 2016 Table I): uniform ball 1.49847 (paper 1.498),
  ρ∝(1−r) with 4096 shells 1.63783 (paper 1.638).
- cand_k65536.json: B = 1.701363854282457603962148 ± 3.5e-33 (128 bit; 256 bit gives radius 5.5e-70, same
  digits). Certified Λ_2/A_3 ≥ 1.7013638542824576 > record 1.70136270526712 by 1.14901533760e-6.
  Unnormalized: Λ_2 ≥ 1.2565571893858 (record 1.25655634077).
- Rigor of the coupling: the antipodal map T(x) = −f(|x|) x/|x| is an involution pushing ρ/2 to itself, so
  (X,T(X)) is a symmetric 2-point law with marginal ρ/2 and W_2(ρ) ≤ E|X−T(X)|^{-1} = W. Hence B is a valid
  lower bound for Λ_2/A_3 whether or not the SCE coupling is optimal (it is, for N=2).

## R2 (r2_check.py, independent code, no python-flint)

- (A) mpmath.iv: H from the field-energy formula D/2 = ∫ N(r)²/(2r²) dr (+2 for r>1), J by iv cube roots,
  W by trapezoid per piece with remainder h³/12·max|g''| (g'' enclosed by interval evaluation of the explicit
  second derivative; t∈[0,c·2^-60] bracketed by monotonicity, geometric split above).
  65536 file: B ∈ [1.7013638540984028502, 1.7013638542824789379] (contains the Arb value; lower end beats the
  record by 1.1488e-6). 1024 file (64 sub-steps): [1.7013627150633610086, 1.7013627152483961069].
- (B) float64 in the RADIAL coordinate over the full range: W = ½∫_0^1 dN(r)/(r+f(r)), GL-16 per r-piece,
  r = 1 − v³ at the edge. 65536 file: 1.701363854282465 (Arb 1.7013638542824576, diff 7e-15). Titov file:
  1.701362712892600 (Arb 1.7013627128926006).
- Red team: malformed inputs (unsorted, duplicate radius, bool/float ticks, negative mass, wrong total,
  outer radius ≠ 1) are all rejected by certify.read. Vacuum-gap file (3 shells, empty middle shell): Arb
  W = 0.94897148013495655800781414061584 equals an independent 30-digit mpmath.quad of ∫_0^1 dt/(q(t)+q(2−t))
  to all digits. The float radial check is weaker on such coarse 3-shell data (1.7e-10 off) but the iv
  enclosure contains the value.
- First attempt of (A) bracketed the whole first piece by monotonicity: too wide for the 1024 file
  (6.4e-8); fixed by the geometric split.

## R3 clean replay

Fresh copy of the package, `python -I`: build.py regenerates submission/shells.json byte-identically, certify
(128 and 256 bit) and r2_check reproduce all numbers above. newton.py run1.npy → alt_1024/shells.json
regenerated byte-identically (run1.npy = opt.py from #201's shells, 30000 L-BFGS its cap, ftol stop at 1.7013627146628).
Full output: check_output.txt in the package.

## Verdict

Certified record (own verifier, two independent implementations): Λ_2/A_3 ≥ 1.7013638542824576 with a
65536-shell trial, +1.149e-6 over #201. Official checker not runnable (gated). If it caps shells at 1024
(likely, unverified), the checker-format alternative alt_1024/shells.json gives 1.70136271524719464 ± 1e-32:
+9.98e-9 over #201's recorded score but only +2.35e-9 over #201's actual trial value; the checker's own
enclosure for #201 sat 7.6e-9 below the true value, so checker acceptance of the 1024 file is plausible but thin.
Trajectory export (required by join.txt for record improvements) still has to be made by the lead.

## R4: referee and framing fix (2026-12-11)

- Adversarial referee (referee_report.md): GAP FOUND (fixable) on framing; math sound. Functional and
  inequality direction confirmed, certifier rigorous, independent recomputation agrees to 22 digits on
  both package files (float64 precision on #201/#196), ordering new > #139 > alt_1024 > #201 confirmed.
- Correction to R0 ("No later PC-1610 issue"): issue #139 (B. Irwin, 2026-12-03, bench Problem 35 =
  task lieb-oxford-finite-n, same constant C(2) = Λ_2) has an N=2 value certified by that task's official
  checker: C(2) ≥ 1.256557187946811, i.e. Λ_2/A_3 ≥ 1.70136385233406 (witness:
  BenedictIrwin/openphysics-lieb-oxford@a2e4b614d381, submission/N2.json, 20,000-segment quantile).
  - Gain of the 65,536-shell witness over #139: +1.95e-9 (+1.44e-9 in Λ_2). This is the gain over the
    best public certified value. The +1.149e-6 holds only relative to the PC-1610 tracker record #201.
  - alt_1024 (1.70136271524719) is 1.14e-6 BELOW #139: an improvement over #201 only.
  - Both #139 and this witness sit at the radial-antipodal ceiling (≈ 1.7013638545); the radial
    construction looks saturated at the 1e-9 level.
- Shell cap: no public written limit, but Titov's generate.py caps at 1024, his trace shows he knew the
  continuum value (≈ 1.70136386) and still submitted 1024, and Chen's solve.py hard-codes 1024. The
  65,536-shell file may be rejected. Action: request HF access (one click, auto-approved) and run
  tests/verifier/check.py on submission/ and alt_1024/ before posting.
- Wording: "stationary density" → "a witness built from a stationary profile". README.md, issue_draft.md
  updated (#139 cited, both gains stated, credits for #139/#196/#201, referee section). SHA256SUMS regenerated.

## 2026-12-11: checker size cap (#531)

On #531, attempt 1, the official checker rejected the 65,536-shell file: "Expected a regular JSON file no larger than 65536 bytes." This is a file-size cap, and no shell-count cap was reported. With `code/build.py` the sizes were K = 2600 → 65,396 bytes, 2700 → 67,630 and 2750 → 68,654, so K = 2600 is the largest monitor-placed file under the cap. Certified B = 1.701363677538762030 ± 4.2e-32 (Arb). The independent interval is [1.7013636775101819, 1.7013636775388417]. That is +9.72e-7 over #201 and −1.75e-7 vs #139. `submission/` now holds K = 2600, and the 65,536-shell file moved to `certificate_65536/`. The issue was edited and `/recheck` requested.
