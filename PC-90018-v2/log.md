# PC-90018 work log (critical temperature of the 1D inverse-square Ising chain)

## 2026-12-10 choice
- Candidates screened: Problem 13 (two prior submissions #91, #161), Problem 69 / PC-1614 (counterexample-only, BCC surely optimal),
  Problems 4/6/34/37/39 (crowded tracker). PC-90018: zero issues in tracker cache (469 issues, 2026-12-10), not in taken list,
  numeric criterion (certified interval for t_c), checked 2026-12-10.
- Best published rigorous bracket: Douglas & Mghirbi, "Which critical temperatures are computable?" v2.0.0 (Zenodo 24665146),
  Theorem B.1: 631/1000 < beta_c < 11544/7225 for J_r = r^-2 (energy -sum_pairs J s s). Problem convention K = beta, t = 1/K,
  so t_c in (0.62587, 1.58479). Numerical: Tower et al. Tc_RG = 1.557(3), Tc_MC = 1.544(3); Luijten-Messingfeld / Thouless-jump 1.5228(9).
- Plan: push their lower (no-order) certificate one notch (larger range R / truncation) -> smaller upper bound on t_c.
  Code: github.com/Apsiape/critical-temperatures paper/programs-bracket (public, downloaded to ext/).

## R1 exploration (float probes, not certificates)
- Re-ran the authors' lower engine logic in float (code/probe.py, derived from ext/lower_two_tail_certificate.py):
  beta=0.631, u=0.890164: secant (bound on m) R=8 0.89769, R=10 0.89517, R=12 0.89308 (authors R=16: 0.88973), cap 1/sqrt(2 beta)=0.890165.
- Sensitivity at R=10: scaling the GHS field (missing tail mass) by 1/2 -> secant 0.8379, by 1/4 -> 0.7009 (diagnostic only).
  beta=0.645 at R=10: secant 0.9124 vs cap 0.8805.
- Deficit of the authors' two-node minorant (R=16, tau=40): 0.00985 total, of which 0.0083 at r>=64. The far tail is the loss.
- LP-designed minorants (code/design.py): adding one slow exponential (c=0.006..0.01) cuts missing from 0.0098 to 0.0032 (R=16)
  and from 0.0155 to 0.0049 (R=10), at cost A3~4.2 (polynomial degree ~24 on that coordinate).
- code/probe3.py: own k-tail float engine; reproduces authors' R=10 two-tail secant 0.895173 exactly (power and ARPACK).
- R=8 comparison (probe4, ARPACK): 2-tail (LP a, c=0.0634,0.2366) secant 0.897397; 3-tail (c=0.0634,0.24,0.0125; P=20,10,22)
  missing 0.00592, secant 0.889917 < cap 0.890165 at beta=0.631. A 3-tail R=8 run matches the authors' R=16 margin. 378 s.
- Box memory tight (3 GB free of 32); ARPACK ncv=20 at 5.9M entries hit an allocation failure; use NCV=6.
- R=11 3-tail (c=0.046,0.17,0.009; P=20,10,22), beta=0.634, u=0.88805: secant 0.89208 > cap 0.88806 -> FAILS (2218 s).
  Interpolation suggests the R=11 3-tail threshold is beta ~ 0.632.
- code/cert.py: certified engine (exact rational minorant/field/truncation/final test; binary64 Collatz with a priori
  nonnegative-sum error bound; Decimal correctly rounded exp for weights). Smoke test R=4 beta=1/2 succeeds.
- Running cert.py b632.json (R=11, beta=632/1000, u=88945/100000, P3=24).
- CERTIFIED (R1): cert.py b632.json -> success, beta_c > 632/1000. lambda(H) in [1.0829691081960253,1.082969108196195],
  lambda(H+1/20000) in [1.0830172211277256,1.0830172211280302]; exact margin 4.63e-8; secant 0.888524 < u = 0.88945;
  1-2 beta u^2 = 566841/25000000000 > 0. 1783 s (first attempt died on a box-wide memory allocation failure; rerun with NCV=5).
  => t_c = 1/beta_c < 1000/632 = 1.582278 (published: 1000/631 = 1.584786).
- Red-team engine (redteam.py) smoke test R=4 agrees with cert.py to 1e-12 in margin.
- R2 RED-TEAM PASSED: redteam.py b632.json (separate arithmetic model, separately derived matrices/weights/tail bound):
  lambda0 in [1.0829690759003796,1.0829690761974977], lambda1 in [1.0830171888188473,1.0830171891146287],
  success true, margin 4.604e-8, secant 0.888529 (1652 s). An earlier run was killed externally (exit 127, box memory).
- Added underflow guards to cert.py (min nonzero matrix entries per tail 1.9e-39, 1.5e-18, 1.1e-58; trial min ~1.5e-3; |exponent|<4).
- R3: clean replay of the final cert.py from submissions/PC-90018/submission.
- R3 PASSED: final guarded cert.py replayed from a clean folder: lambda0 in [1.0829691081959478,1.0829691081962507],
  lambda1 in [1.0830172211277083,1.0830172211279574], success true, margin 4.6306e-8, secant 0.8885239 (892 s).

## Verdict (v2): K_c = beta_c > 1589/2500, i.e. t_c < 2500/1589 = 1.573317 (the v1 entry below, 632/1000, is superseded)
beta_c > 632/1000, i.e. t_c < 1000/632 = 1.582278 (previous certified 1.584786). Small improvement of the published certified upper
bound; partial result (target width 0.006 not reached; order side unchanged at t_c > 7225/11544). Nothing posted.
Not tried: beta ~ 0.6323 (estimated R=11 limit); R >= 12 or a 4th tail (needs >2 GB RAM on this box).

## v2 session (2026-12-10, continuation; goal: push certified K above 632/1000)
- New float probe engine v2/fastprobe.py (numba column-blocked kernel v2/kern2.py, own Krylov-Schur solver v2/ks.py;
  ARPACK spent ~0.8 s overhead per step at 11.8M states). Re-validated on the certified R=11 point (beta 0.632,
  c=0.046,0.17,0.009, P=20,10,24): secant 0.8885240 (certificate: 0.8885239).
- Probe finding: the raw secant log(l1/l0)/s0 is insensitive to the degrees P (R=8: P 17,9,25 vs 12,6,18 differ by
  1.4e-6 in the secant); delta only enters as the explicit -log(1-delta)/s0 term. Probes therefore use small P (delta<=1e-6
  per tail), certificates use full P.
- LP + Nelder-Mead joint fit of decay rates (v2/lpscan.py, scratch lpopt): missing mass R=11 k=3 0.00430; R=12 k=3 0.00396;
  R=8 k=4 0.00258; R=9 k=4 0.00231; R=5 k=5 0.00187; R=6 k=5 0.00158.
- Probe (float) R=7, 4 tails c=(0.1136,0.34194,0.03229,0.00653), missing 0.00294: gap cap-secant(raw) = +0.00254 at beta 0.6335,
  +0.000004 at beta 0.6345 (slope -2.54 per unit beta) -> threshold ~0.6345. For comparison the certified R=11 3-tail
  family has threshold ~0.6324. More tails at small R beat larger R.
- Order side (t_c > 7225/11544): rests on Douglas-Mghirbi Lemmas B.recursion/B.iteration (overlap renormalization, needs
  gamma > 3/4 and s = 2 beta gamma^2 > 1, so this route can never go below beta ~ 0.889) plus the seed Lemma B.seed.
  Float rescan v2/upscan.py reproduces their margins (formula C_phi 0.004345, exact end-segment f(nu) 0.025771). Using f(nu)
  (valid: the proof bounds U_phi below by f(nu) and only then by C_phi) and re-choosing eps at its required value, the margin
  slope is ~ -44 per unit beta, so beta_+ could drop only to ~1.5972 (t_c > 0.62610 vs 0.62587). Marginal; not pursued
  before the main target.
- Probe batch 2 (beta 0.6345, probe degrees, threshold = beta + gap/2.54):
  R=7 k=4 mis 0.00294 -> 0.63450; R=6 k=4 0.00334 -> 0.63421; R=3 k=5 0.00293 -> 0.63315; R=4 k=5 0.00229 -> 0.63472;
  R=8 k=4 0.00258 -> 0.63516; R=5 k=5 0.00187 -> 0.63605. Both the exact range R and the missing mass matter
  (R=3 vs R=7 at equal missing: 0.0013 apart).
- v2/cert2.py = v1 cert.py with (i) k tails in the a priori rounding count (GAMMA^(k+1), DEPTH = 2(k+1)+sum(P_i+1)+3;
  identical to v1 for k=3), (ii) trial vectors from the numba kernel + Krylov-Schur + power polish (no proof burden),
  saved in float64. Smoke test t4.json reproduces the v1 margin 8.66436e-6. v2/redteam2.py = v1 redteam.py with only the
  exact-minorant range generalized (first M>=400 with q_i <= (M/(M+1))^2; v1 asserted M=400, which slower tails violate).
  v2/rt_trial.py precomputes red-team start vectors at the red-team's own field (it uses a tighter tail-sum bound,
  so cert2 vectors start ~1e-9 off and its power iteration would need hundreds of steps). Smoke test t4k4 (4 tails)
  passes in both: margins 8.96738e-6 / 8.96738e-6.
- Running cert2 r8k4_635.json (R=8, beta 635/1000, 4 tails, P=13,7,19,25, 14.9M states). Next: r5k5_6356.json
  (R=5, beta 6356/10000, 5 tails, P=12,6,16,20,25, 27.0M states, delta 2.8e-9).
- CERTIFIED (cert2.py, Implementation 1): r8k4_635.json (R=8, beta=635/1000, u=177471/200000, s0=1/20000, 4 tails
  c=(0.10175,0.30861,0.02875,0.00577), P=(13,7,19,25), 14.9M states): lambda(H) in [1.102889619434247,1.102889619436229],
  lambda(H+s0) in [1.1029385320298992,1.1029385320318947]; success true, margin 1.794e-8, secant 0.8869963 < u=0.887355,
  jump gap 13608193/4e12 > 0. 1396 s. => t_c < 1000/635 = 1.574803. (First attempt died on a box-wide allocation failure
  in the Krylov basis; rerun with NCV=7.)
- R2 RED-TEAM PASSED (redteam2.py, Implementation 2) on r8k4_635.json with start vectors from rt_trial.py:
  exact checks passed (delta 1.302e-9, missing 0.00258139); lambda0 in [1.1028895865966684,1.102889586598645],
  lambda1 in [1.102938499171958,1.1029384991739366] (1 power step each; its field is slightly smaller than cert2's);
  success true, margin 1.7954e-8, secant 0.8869959. 451 s.
- cert2.py gained an optional start-vector argument (no proof burden; every checked step recomputed). R=5 k=5 run
  restarted with WIDTH=1e-10, KSTOL=1e-11 (trial polish target; expected margin ~5e-8, so 1e-10 widths cost nothing).
- R3 clean replay of r8k4_635 from the package folder (1 thread, start vectors from the first run) running in
  work/PC-90018/replay_r8.
- R3 CLEAN REPLAY PASSED for r8k4_635: packaged cert2.py run in a fresh folder (work/PC-90018/replay_r8, 1 thread,
  start vectors from R1): lambda0 in [1.1028896194352746,1.1028896194369466], lambda1 in [1.1029385320308456,
  1.1029385320324312], success true, margin 1.79376e-8, secant 0.88699626 (131 s). Its record (program_sha256 = packaged
  cert2.py) is submissions/PC-90018-v2/submission/r8k4_635.cert.json. => t_c < 1000/635 certified three ways.
- s0 lever (float, R=7 k=4, beta 0.6345): raw secant 0.888334 / 0.887702 / 0.887528 / 0.887493 at s0 = 2e-4 / 5e-5 /
  1e-5 / 2e-6, i.e. secant - p' ~ chi s0/2 with chi ~ 8.4 (2.1e-4 at s0 = 5e-5). Shrinking s0 needs delta to shrink in
  proportion (delta/s0 enters the secant), so the net gain is <= ~1e-4 in beta; not used.
- R=5 k=5 cert (27.0M states) runs at ~3-4 s per matvec (kernel bench: 3.8 s at 4 threads); first field ~45 min.
- R=5 k=5 first attempt (19:51-21:10 ET) stopped by PID after 77 min without a first trial vector: with NCV=6 the
  Krylov-Schur call kept p=5 Ritz vectors, so each restart added a single vector and the run was dominated by
  single-threaded restarts (~1.4 cores busy). Fixed in cert2.py/rt_trial.py: p = min(5, max(2, NCV//2)) (trial-vector
  code only). The red team's exact stage on r5k5_6356 already passed (delta 2.848e-9, missing 0.00187438).
- Relaunched 21:13 ET: chain3.sh = cert2 (6 threads, NCV=7) -> rt_trial (warm) -> redteam2 + clean replay (replay_r5).
- R=5 k=5 second run (21:13-21:48 ET, cert2.py, cold, 6 threads, NCV=7): both checked Collatz brackets computed,
  lambda0 in [1.1480948267188034,1.1480948268086273], lambda1 in [1.148145684557623,1.1481456846574198], then the
  record writer died: str() of the exact delta Fraction (> 4300 digits) hit Python's int-printing limit. Not counted.
  Fix: sys.set_int_max_str_digits(0) right after t0 in cert2.py (printing only; the checked arithmetic is untouched).
- R3 CLEAN REPLAY PASSED for r5k5_6356 (21:59-22:01 ET): final packaged cert2.py in a fresh folder
  (work/PC-90018/replay_r5, 6 threads, start vectors from the run above): lambda0 in [1.1480948267382582,
  1.1480948268052018], lambda1 in [1.1481456845737166,1.1481456846103213]; success true, margin 4.7312e-8, secant
  0.8859898 < u = 0.886936, jump gap 69706179/19531250000000 > 0 (110 s). program_sha256 = packaged cert2.py.
  => beta_c > 1589/2500, t_c < 2500/1589 = 1.573317 (Implementation 1).
- rt_trial for r5k5_6356: field 0 done (45 KS + 61 polish matvecs, width 9.96e-11); field 1 died on a box-wide
  allocation failure (about 5 GB free on the box). redteam2 then ran field 0 alone: 1 iteration, lambda0 in
  [1.1480947925752707,1.1480947926738407], and stopped at the missing field-1 start file.
  rt_trial.py gained env ONLY=0|1 (redo one field; no proof burden). Relaunched 22:17 ET: chain5.sh = rt_trial ONLY=1
  (NCV=6) -> full redteam2 -> R=8 replay with the final cert2.py (replay_r8b, so the packaged record's
  program_sha256 matches).
- rt_trial ONLY=1 for r5k5_6356 field 1 done (48 KS + 128 polish, width 1.0e-10). redteam2 attempt 1 passed field 0
  (lambda0 in [1.1480947925752707,1.1480947926738407]) and died at field 1 on a machine-wide MemoryError (it could not
  allocate 6 MB; other jobs on the box). Retried at 22:39 ET with ~8 GB free.
- R2 RED-TEAM PASSED for r5k5_6356 (redteam2.py, Implementation 2): exact checks passed (delta 2.848e-9, missing
  0.00187438); lambda0 in [1.1480947925752707,1.1480947926738407], lambda1 in [1.1481456503274825,1.1481456504265488],
  1 iteration each; success true, margin 4.7329e-8, secant 0.8859895 (384 s). 22:45 ET.
- R=8 replay with the final cert2.py (work/PC-90018/replay_r8b, 6 threads, warm): success, margin 1.79377e-8 (49 s);
  its record replaces submission/r8k4_635.cert.json so program_sha256 matches the packaged cert2.py.
- RESULT v2: beta_c > 1589/2500 = 0.6356, t_c < 2500/1589 = 1.573317 (certificate A: R=5, 5 tails, 27.0M states),
  certified by cert2.py (replay from the package) and redteam2.py; second certificate B: beta_c > 635/1000,
  t_c < 1.574803 (R=8, 4 tails), certified three ways. Order side unchanged (t_c > 7225/11544 = 0.62587).
  Package: submissions/PC-90018-v2. Not tried (no probe run): k = 6 tails, or R = 6 with 5 tails; each needs >= 54M
  states (432 MB per vector), which does not fit the 4 GB limit with NCV = 7 Krylov vectors.
- Referee (23:30 ET): independent adversarial referee verdict SOUND (referee_report.md). Wording fixes only, no math or
  certificate change: README cone note now covers the substitution step; certificate B called a second certificate
  (same method and code); issue_draft no longer cites the unposted 1000/632 as earlier work; related work names
  physics-commons #174 (Monroe 1994) and Douglas & Mghirbi as the record. The referee's note on the lower rounding
  factor (round-to-nearest errs by <= u/(1+u), so fl(x) >= x/(1+u)) is one sentence in README's Arithmetic item, citing
  cert2.py:140. Exact recheck of both stored records with cert2.py's exact prelude (no transfer-matrix step): every
  stored value reproduced; margins 4.731227262408327e-08 and 1.793773797508162e-08, as in check_output.txt.
- Cleanup (00:06 ET, 2026-12-11): a comment briefly appended to cert2.py:140 was removed again from the package and
  from work/PC-90018/{v2,replay_r5,replay_r8b}, so each cert2.py hashes to the program_sha256 in both .cert.json
  records, 1b165028f12c9cf8b3639f954299a261972a7ff644313e20ff228467a46db143 (no code changed; no certificate rerun). Douglas & Mghirbi now
  described as posted (Zenodo preprint 24665146 v2.0.0), not published; issue_draft says "a second implementation
  (independent arithmetic and code)" instead of "two independent programs". SHA256SUMS regenerated.
