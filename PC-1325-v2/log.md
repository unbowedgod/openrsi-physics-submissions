# PC-1325 work log (SCOUT-A solver, 2026-12-11, times ET)

Problem: does BCC minimise the radius-averaged spherical-window number-variance coefficient B in 3D?
Record before this work: tracker issue #327 (Kangqiao Liu, 2026-12-08), lower bound B >= L > 0.80005
(degree-15 certificate), BCC value B_BCC < 0.80865104, so any improvement over BCC is < 1.064%.

## Scouting and claim
- 00:36 Claimed `work/PC-1325`. Reason: #327's own `higher_degree_results.json` shows the dual bound rising with
  every degree (J=2: 0.78279 ... J=10: 0.79673; J=15 certified: 0.80005). Their log says higher-degree searches
  "were not uniformly successful", i.e. they stopped for numerical reasons, not because the family was exhausted.
- Read #327's `proof.md` (lower-bound principle eq. (4): B >= f(0) - int f for continuous, compactly supported, even
  f >= 0 with fhat <= 8 pi^2/k^4; test family eq. (6)-(12)).

## R1: solve
1. First idea (abandoned): sum-of-squares family q = delta_0 - sum M_ij sigma_i*sigma_j over sphere shells
   (fhat <= 8pi^2/k^4 would then hold automatically). Clarabel failed at iteration 1. Analysis: near the outer edge of
   the support, f ~ -M_ii (r - 2 rho_i)^4/(24 rho_i^2) < 0 for the largest shell with M_ii > 0, so the only feasible
   member of this family is f = 0. That is a structural infeasibility, not a solver problem.
2. Switched to #327's family F(sinc^2(a k)) and re-parametrised F in the Bernstein basis (Fourier constraint becomes
   beta_k <= 1 after degree elevation). Real-space rows (H_{2l} of #327 eq. (9)) are evaluated in arb ball arithmetic
   at 12J+200 bits, then rounded. LP solved with scipy/HiGHS. Sampled-LP values (not certified):

   | J | a | sampled LP bound |
   |---|---|------------------|
   | 10 | 0.346 | 0.798994 |
   | 15 | 0.341 | 0.800176 |
   | 20 | 0.340 | 0.800641 |
   | 25 | 0.273 | 0.801071 |
   | 30 | 0.239 | 0.801635 |
   | 40 | 0.240 | 0.802368 |
   | 60 | 0.232 | 0.803073 |

3. Exact certification of the raw J=60 solution failed: G(r) was negative near r = 76.8, and later near 92.45.
   Diagnosis: (i) the HiGHS default feasibility tolerance of 1e-7 lets G dip below zero at sample points; (ii) for
   large r, G is dominated by the top monomial coefficients, and double-precision cancellation hides the sign.
4. Fix (`lp2.py`): mixed basis F = F_low (Bernstein, degree l0-1) + sum_{l >= l0} g_l u^l with g_l >= 0 enforced as
   exact variable bounds. Then G(r) = sum_{l > m} c_l H_{2l}(r) >= 0 on [2(l0-1), 2J] holds exactly, because all
   those c_l are >= 0 and H_n >= 0. Real-space samples are taken only on (0, 2(l0-1)), with a normalised margin of
   1e-6 and tolerances of 1e-10. A cutting-plane loop (`adapt3.py`) locates negative pieces exactly (Bernstein
   bisection on the exact piecewise polynomials), adds those r as rows, and re-solves.
5. **J=30, l0=27, D=60, a=239/1000: the loop converged in 3 iterations (11, then 5, then 0 negative points), and the
   exact certifier passed.** Certified L = 0.801237212331603142583850798877 +/- 3.2e-31.
6. J=40 and J=50 attempts: HiGHS reports numerical difficulties (status 4) as soon as cut rows are added. The best
   uncertified J=40 value with l0=27 is 0.80187. Blending J=40 with the certified J=30 solution (convex, t=1/20
   and t=1/8) still fails near r=52.2, where the J=30 function is already tiny. Not certified; not claimed.

## R3: exact clean replay (`certify.py`, exact rationals; arb only for the final number, enclosing pi, a, A and C)
- Fourier: beta_30 = beta_29 = 0 (F(1)=F'(1)=0). All 61 degree-60 Bernstein coefficients of F are <= 1. The largest
  is 1 - 8.3e-31 (at k = 21; the "1.0" in the output is float rounding), so F <= 1 on [0,1].
- Real space: the leading coefficient c_30 > 0; G >= 0 on every piece [2m, 2m+2], m = 0..29, by exact integer
  Bernstein coefficients on adaptively bisected intervals (80 Bernstein polynomials computed: 55 accepted leaves,
  all coefficients nonnegative, and 25 parents with a negative coefficient that were bisected).
- Bound: A = 1.41870356..., C = 9.22225804..., L = pi a A - (8 pi^2 a^4/9) C in [0.8012372123316031, 0.8012372123316032].
- Output: `check_output.txt`.

## R2: independent red-team (`r2_check.py`, mpmath only, Fourier side)
See `r2_output.txt`. It recomputes L from the Fourier side, f(0) = 4a int F(sinc^2 z) z^-2 dz minus
int f = (4 pi^2 a^4/9) F''(1), without #327's real-space formulas. It cross-checks f(r) from numerical Fourier
inversion against the closed form (#327 eq. 11), samples F on 20,001 points, and recomputes B_BCC = E_FCC(2)/(2 pi^2)
by a direct lattice sum.

## Commands
```
python lp2.py 30 27 60 1e-6 96 0.239          # one LP (R1)
python adapt3.py 30 27 60 1e-6 96 0.239 8     # cutting-plane loop -> cert_J30_l27.json (R1)
python -I certify.py certificate.json         # exact replay (R3)
python -I r2_check.py certificate.json        # independent numerical red-team (R2)
```
Software: Python 3.11, numpy 2.4, scipy 1.17 (HiGHS), python-flint 0.9 (fmpq, arb), mpmath 1.3.

## R2 result (r2_output.txt)
- L recomputed from the Fourier side only: 0.8012372123316032. Matches the exact certifier (0.80123721233160314...).
- f(r) by numerical radial Fourier inversion against the #327 closed form at s = r/a = 0.5, 1, 2, 4, 8:
  |diff| <= 4.6e-9, the inversion-quadrature truncation level.
- F sampled on 20,001 points of [0,1]: max 0.99999999962 <= 1. F(1) ~ 5e-69 (rounding), F'(1) = 0 exactly.
- B_BCC by an independent Ewald sum: 0.8086510275718787, identical for splitting t0 = pi and 1.5 pi.
  #327's 0.80865103060 is its certified UPPER bound on B_BCC (`certified_BCC_upper_bound_decimal_display`), not
  its value; the 3e-9 difference from the Ewald value is enclosure slack. The ratio uses U < 0.80865104. L/U > 0.99083.
- First R2 attempt (tanh-sinh quadrature at 40 digits) gave nonsense (1.7e10), from round-off at nodes ~1e-30 near
  z=0. Fixed with Gauss-Legendre at 80 digits. Recorded for transparency.

## Verdict
SUBMISSION READY (pending the human's approval to post): certified L > 0.80123721 vs the record 0.80005 (#327).

## Continuation v2 (2026-12-11, 03:00-07:00 ET): extended-precision LP, degree 40+
Goal: certify a bound above 0.8012372123 (degree 30) at degree >= 40. Code in `work/PC-1325/v2/`.
- Root cause of the v1 failures at J >= 40: double precision. In the free Bernstein basis the real-space rows
  cancel by factors up to C(J,J/2) * ... (c_l reach 1e17 at J=40 and 1e25 at J=60; the final degree-60 certificate has max |c_l| = 1.06e35), so HiGHS could neither keep
  G >= 0 between samples nor report a clean solution. The l0 trick (c_l >= 0 for l >= l0) made the tail exact but
  cost ~4e-4 in the bound at J=30.
- New solver (`v2/hp.py`): Mehrotra predictor-corrector interior-point method written on python-flint `arb_mat`
  (midpoints only, 640-900 bits); data rows H_{2l}(r) evaluated in arb at 12J+300 bits; no l0 restriction (free
  Bernstein basis beta_0..beta_{J-2}, beta_{J-1} = beta_J = 0). Validated against HiGHS at J=20 (0.8007604030 both).
- Driver (`v2/run3.py`): IPM solve -> round beta to the 2^-200 grid -> exact piecewise G (fmpq) -> exact
  Bernstein bisection (depth 10) for negative points -> point cuts at each negative cluster's exact minimiser.
  New: for every depth-10 dyadic interval whose Bernstein test stays undecided (G positive but too close to 0 for
  the certifier's depth-12 test), the LP gets "all degree-(2J+2) Bernstein coefficients of G on that interval
  >= 0" as linear rows in beta (exactly the certifier's pass criterion). Then the UNCHANGED package certify.py runs.
  a is then moved to a* = (9A/(32 pi C))^(1/3) and the loop repeats with the same cuts.
- Bugs hit and fixed: (1) cut de-duplication kept an existing row instead of the negative point, loop stalled;
  (2) J=60 rows near r = 2J have entries ~1e-450, which underflowed to 0.0 in the float row-norm, left the rows
  unnormalised and made the LP look infeasible (dual blow-up); norms now use exact arb/Fraction exponents;
  (3) J=60 IPM needs ~185 iterations, cap raised to 400 and unconverged solves no longer drive the a-update.
- Margin: row-normalised margin eps. eps = 1e-9 alone failed the certifier (G positive but undecided at depth 12
  near r = 27.42 at J=30); eps = 1e-6 passes but costs ~1.5e-5; eps = 1e-8 plus Bernstein-interval rows passes and
  keeps the bound.

Certifier results (all with the package `certify.py`, unchanged; PASS = exact):
| run | J | D | a | eps | L (arb ball) | PASS |
|---|---|---|---|---|---|---|
| J30e6_0 | 30 | 60 | 239/1000 | 1e-6 | 0.801606922532461665005545469220 +/- 2.4e-32 | yes |
| J30_D60_e9 | 30 | 60 | 239/1000 | 1e-9 | 0.801621463517940384603577619902 | no (piece 13 undecided) |
| J40e6_0 | 40 | 80 | 6/25 | 1e-6 | 0.802335014089491268371276648636 +/- 4.4e-31 | yes |
| J40e6_1 | 40 | 80 | 12001/50000 | 1e-6 | 0.802335021994902405378033209527 | no (piece 19) |
| J40e6_2 | 40 | 80 | 12001/50000 | 1e-6 | 0.802335021993158591769904289551 +/- 3.0e-33 | yes |
| J40e8_0 | 40 | 80 | 6/25 | 1e-8 | 0.802360008345634790970660106472 | no (piece 17) |
| J40e8_1 | 40 | 80 | 6/25 | 1e-8 | 0.802360008341457213720605324719 +/- 3.6e-31 | yes |
| J40e8_2 | 40 | 80 | 24003/100000 | 1e-8 | 0.802360039943090300036011078752 | no (piece 19) |
| J40e8_3 | 40 | 80 | 24003/100000 | 1e-8 | 0.802360039937621316154206069848 +/- 1.7e-31 | yes |
| J40e8_4 | 40 | 80 | 6001/25000 | 1e-8 | 0.802360042836137397053008127029 | no (piece 19) |
| J40e8_5 | 40 | 80 | 6001/25000 | 1e-8 | 0.802360042834366572492058593837 +/- 1.7e-31 | yes (best J=40) |
| J60e6_0 | 60 | 120 | 29/125 | 1e-6 | -15.6458745596 (unconverged IPM, bug 2) | yes, but useless |
| J50e8_0 | 50 | 100 | 59/250 | 1e-8 | 0.802785814591383151705249942111 | no (piece 24) |
| J50e8_1 | 50 | 100 | 59/250 | 1e-8 | 0.802785814590204467382736785382 +/- 8.4e-33 | **yes (best)** |

- J=60 (D=120, a=29/125, eps=1e-8): after fixing the underflow the IPM converges (~185-205 iterations, ~6 min per
  solve on the shared machine). Cut rounds: 1080 -> 336 -> 158 -> 37 negative points; restarted from the checkpoint
  with denser cuts (1/256 comb per negative cluster). Sampled LP value before the last cuts 0.8031140.
- Package: `submissions/PC-1325-v2/` built by `v2/make_pkg.py` from the best certified certificate (runs the
  unchanged certify.py and r2_check.py, writes README/issue_draft, regenerates SHA256SUMS). The degree-30 v1
  certificate stays as `submission/certificate_J30.json` with `check_output_J30.txt` and `r2_output_J30.txt`.
- Process notes: jobs ran as single-threaded Python processes (at most 3 at a time, 200-900 MB each), stopped only
  by PID. PowerShell Start-Process stalled on the loaded machine; one J=50 relaunch died silently and was rerun.

### J=60 certified (06:38 ET)
| run | J | D | a | eps | L (arb ball) | PASS |
|---|---|---|---|---|---|---|
| J60e8_0 / J60b_0 | 60 | 120 | 29/125 | 1e-8 | 0.803113971508224151946738213670 | no (piece 35 undecided) |
| J60b_1 | 60 | 120 | 29/125 | 1e-8 | 0.803113971505511296472108834286 +/- 3.0e-31 | **yes (best)** |

- J60b_1 = J60e8 checkpoint (333 cut points) + 7 Bernstein-interval constraints (7 x 123 rows), 2153 LP rows,
  IPM 216 iterations at 900 bits. No a-update was run (a* = 0.231915 vs a = 0.232; gain would be ~1e-8).
- Final: B >= L = 0.8031139715055112964721... (degree 60), vs v1 0.8012372123316031 (degree 30), vs #327's
  certified 0.8000524872176701 (shown as 0.80005): +3.0615e-3 (v1 was +1.1847e-3).
  L / B_BCC(upper 0.80865104) > 0.99315: BCC can be beaten by less than 0.685%.
- The package `submissions/PC-1325-v2/` was rebuilt around the J=60 certificate (make_pkg.py: unchanged certify.py
  -> check_output.txt, unchanged r2_check.py -> r2_output.txt). J=50 (0.8027858146) and J=40 (0.8023600428)
  certificates stay in `work/PC-1325/v2/` (BEST_J50_cert.json, BEST_J40_cert.json).
- Background-limit note: two Bash background jobs (J=50 round 2, first J=60 continuation) hit the 30-minute default
  background limit; their checkpoints were used, no certified result was lost.

## Referee follow-up (2026-12-11, 07:15-07:50 ET)
- v1 referee (`referee_report.md`, copied from the workspace): verdict SOUND, wording fixes only. v2 is checked by the
  byte-identical `certify.py` (SHA-256 fcef1946..., same as v1).
- Independent recheck of the degree-60 certificate with the referee's own checker (sympy and Fractions, exact root
  isolation, no python-flint), adapted only for the degree: `submission/referee_check.py`. PASS in 6 min 43 s.
  1 - F has no roots on [0,1], so F < 1 strictly, with max F(0) = 1 - 2.41e-35. All 60 real-space pieces are
  nonnegative; the only zeros are at r = 0 (simple) and r = 120 (order 122). L = 0.8031139715055112964721088342863
  matches. B_BCC by theta functions = 0.808651027571879. The float64 Fourier-side f(0) line in that checker agrees only
  to 1.15e-7 at degree 60, because 40 Gauss-Legendre nodes per half-period are too coarse for sinc^120. With more nodes
  it agrees to 5e-10, the float64 floor (|beta| up to 8.6e7). Details are in `referee_recheck_output.txt`.
- Numbers re-derived for the degree-60 certificate: the largest degree-120 Bernstein coefficient is beta_0 = F(0) =
  1 - 2.41e-35 (not "1.0"). certify.py computes 266 Bernstein polynomials: 163 accepted leaves, all nonnegative, and
  103 bisected parents. 17 of the 60 pieces were split, at most 10 levels deep. The gain over #327's certified
  0.8000524872176701 is 3.0615e-3 (3.0640e-3 over the rounded 0.80005).
  L/0.80865104 = 0.9931527, so 1 - L/U = 0.6847%.
- Wording fixed in README.md and issue_draft.md: exact maximum Bernstein coefficient; "accepted leaves" instead of
  "all N polynomials nonnegative"; exact gain; 0.80865103... called #327's certified upper bound, with the independent
  B_BCC = 0.808651027571879; "stationary" in the issue title; the result credited as #327's dual bound taken to degree 60
  with a high-precision interior-point LP; the maintainers' review of #327 (starting 2026-12-12) noted, since any flaw
  there carries over; a referee line added; "arb only encloses pi" corrected.
