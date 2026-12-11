# P44 log: Short amplitude-robust global Rydberg CZ gates (Problem 44, rydberg-robust-cz)

## 2026-12-10 R0: reading
- Catalog entry (commons.json, no 44): record line 14.32 (Jandura-Thompson-Pupillo PRX Quantum 4, 020336). L2 = match 14.32+-0.005, L3 < 14.315, L4 <= 13.50.
- Task package on HF is gated (401, no token on this machine). Checker (tests/check.py, interval_solver.py) NOT available. Working from public prior repos.
- Prior submissions (all Checker-accepted, L2):
  - #90 Tsuoka: pulse T=14.318766336776192 (M=2048); Paley-Wiener dual certificates: no checker-passing pulse for T<=14.316; no exact zero-error robust pulse for T<=14.3175; PMP shooting estimate T*~14.318737248575 (not validated).
  - #153 Irwin: pulse T=14.318738503241974 (M=2048, saturates checker tolerances: state_error2 9.9996e-11, deriv 9.98e-9); independent proof of T<=14.316 exclusion.
  - #234 Belenky: 14.319250 then 14.31876625 (M=2048).
- So L3/L4 are proven unattainable. Remaining open quantities: T_min,tol in (14.316, 14.3187385], T_min,exact in (14.3175, ~14.318737 numerical).
- Observation: Tsuoka's certificate margins (exact 14.3175: LB 1.00097; tol 14.316: 1.00105) extrapolate linearly to zero near T~14.31874,
  i.e. the Paley-Wiener relaxation looks tight at the PMP optimum. Plan: push the rigorous lower bounds up toward 14.3187.

## R1a: validated UPPER bound on T_min,exact (new; listed as open in #90 after review)
- code/model.py: float64 phase-only model (|Omega|=1, M equal segments), 11 real equations F=0 <=> exact CZ (up to Z phase) with
  zero first-order amplitude derivative: at alpha=1,sqrt2: Re p, Im p, Im(conj h h'), Re p', Im p'; plus Im(h(sqrt2) conj(h(1))^2).
  (p=0 => |h|=1 => Re(conj h h')=0 by unitarity, so the 5 eqs force h'=p'=0.)
- code/newton.py: start = Tsuoka's PMP phase profile pmp_best.txt (T=14.318737251, 1024 samples, public repo), linear interp to M segs,
  plus 30 Legendre modes, Gauss-Newton (min-norm). Converges to |F|~1e-14.
- code/krawczyk.py: python-flint Arb balls (128 bit), unknowns = coefficients of P1..P11 (P0 = gauge, singular), 3 ball-Newton steps on centre
  (|F(centre)|~1e-29), Krawczyk K(X) in int(X) => unique exact zero; also checks Re(h2 conj(h1)^2)<0 on the box.
- Results (all "EXISTS"):
  - M=2048, T=14.3188 (r=5e-12, 2e-12)
  - M=2048, T=14.31877 (r=2e-12)
  - M=8192, T=14.31875 (r=2e-12)
  - M=8192, T=14.31874 = 715937/50000 (r=6e-13; r=2e-12 fails: quadratic ball overestimation)
  => rigorous T_min,exact <= 14.31874 (assuming the 11-eq reduction = task's exact robustness; to be red-teamed in R2).
- M=16384, T=14.318738 = 7159369/500000 (r=2e-13): EXISTS (Krawczyk max|K-c|=5.9e-14 < r, cond 4.2e4, |F(centre)|=3.1e-29). 2m17s.
  => T_min,exact <= 14.318738 rigorously. This is below the best checker-accepted pulse (Irwin #153, 14.318738503, which needs the
     checker's finite tolerances; his near-zero-error 2048-seg pulse is 14.318750897).
- Newton stalls (infeasible for this family/mesh) at M=8192,T=14.318739 and M=16384,T=14.3187375 -> consistent with T_M - T* ~ c/M^2.
- Running: M=32768 T=14.3187375, M=65536 T=14.3187373.

## R2 (partial): independent two-atom red-team (code/redteam.py)
- Full 8-state two-atom model (|0>,|1>,|r> per atom, |rr> removed), independent amplitude errors eps1, eps2, scipy expm per segment;
  no use of the alpha/sqrt2 reduction. Pulse n2048_88 (T=14.3188): max|U_comp - CZ_theta| = 8.6e-14 (float roundoff over 2048 products),
  max Rydberg amplitude 2.0e-15, Richardson FD derivatives |dU/deps1|=6.7e-11, |dU/deps2|=6.7e-11 (FD noise floor ~1e-10;
  raw FD at dl=1e-3 is 6.0e-6 = O(dl^2) term), theta/pi = 0.941363 (matches Krawczyk run). Confirms the 11-equation reduction,
  including the antisymmetric-error condition, on this pulse.
- Probe of Tsuoka's IRLS dual generator (probe.py): T=14.3175 exact, tier 0 (380 atoms, 4000 cosines): min LB 1.000970 at th0=0.94135pi
  (reproduces his 1.000969841).
- M=32768, T=14.3187375 = 1145499/80000 (r=5e-14): EXISTS (max|K-c|=7.9e-15, cond 8.9e4, |F(centre)|=6.1e-29, 7.5 min).
  => T_min,exact <= 14.3187375 rigorously (PMP shooting estimate in #90: 14.318737248575).
- Red-team rt_16384 (expm, two-atom): max|U_comp-CZ|=1.5e-13, Rydberg amp 2.5e-14, FD derivs 4.6e-10 (noise floor; raw dl=1e-3 term 6.0e-6).
- Red-team rt_2048 with second integrator DOP853 (rtol=atol=1e-13): max|U_comp-CZ|=1.1e-15, Rydberg 2.1e-15, derivs 7.9e-11. Agrees with expm.
- Tsuoka IRLS probe, T=14.3175 exact, tier 1 (600 atoms, 6000 cosines): min LB 1.001079 (better than his 1.000970).
- Bug found and fixed in verify_full.py during R2 (|v> coefficient divided by a twice; two-level Rydberg update used sin/a instead of sin).
  Before the fix the full-model check reported |u11+u01^2|=0.10 (caught as inconsistent); after the fix residuals are ~1e-30.
- Analytic re-derivation of the reduction (R2): |11> block H = 1/2(e^{i phi}|11><v| + h.c.), v = a1|r1> + a2|1r>.
  d/deps1 = (1/2) common-mode part [= (1/sqrt2) d/dalpha at alpha=sqrt2 ... scaled] + antisymmetric part coupling |11> to the dark state
  |D> (stationary under H0); its first-order amplitude is -i/(2sqrt2) int e^{-i phi} c_11 dt = c_W(T)/2. So antisymmetric robustness
  <=> no leakage at alpha=sqrt2, and full robustness <=> p(1)=p'(1)=h'(1)=0, p(sqrt2)=p'(sqrt2)=h'(sqrt2)=0. Matches #90's reduction.
- verify_full.py (Arb jets in eps1, eps2, closed-form segment unitaries of the FULL two-atom model, no reduction used), at the Krawczyk centre:
  M=2048 T=14.3188: all residuals <= 2.8e-30; M=16384 T=14.318738: <= 2.0e-29; M=32768 T=14.3187375: <= 4.0e-29.
  (Box mode is honest but wrapping-inflated: residual enclosures ~1e-5 at M=2048; not used as evidence.)
- Lower bound side (not pursued to a certificate): Tsuoka-style IRLS dual, tier 0, worst phase 0.94135pi: LB 1.00036 at T=14.318 (excludes that
  phase), 0.99976 at T=14.3185 (fails); tier 1 at 14.3175 adds ~1e-4. Linear extrapolation: this dual family saturates near T~14.3183,
  i.e. ~4e-4 below the proven upper bound. Closing the exact bracket needs a stronger relaxation (e.g. using |h|^2+|p|^2=1), not more atoms.
  My own lattice-sample LP (code/relax.py) with N=100 was too weak (feasible at 14.3175) and slow; abandoned.

## Checker stand-in (official tests/check.py is gated; not run)
- code/check_pulse.py: Arb ball, full two-atom model, exact rational integer-format pulse (same JSON format as #90/#153/#234).
  Calibration against official verdicts posted in those issues:
  - #90 pulse (T=14.318766336776193): our |<11>+e^{2i th}| 1.27e-15, derivs 1.95e-13 (official: state_error2 8.0e-30, derivative_norm 2.15e-13).
  - #153 pulse (T=14.318738503241974): our errors 1.0e-5 (leak amp 1.0e-5), derivs 8.2e-9 (official: state_error2 1.0e-10, deriv 9.98e-9).
  => same physics/conventions as the official checker to the digits that can be compared.
- code/export_pulse.py: 16384-seg pulse -> integer JSON, scale 8.192e17, T = 7159369/500000 exactly, 936,078 bytes (< 1 MiB).
  check_pulse: errors <= 9.8e-15, Rydberg <= 4.1e-15, derivs <= 1.7e-14. If the official checker accepts 16384 segments
  (unknown: every public submission used 2048), this is a checker-passing pulse 5.03e-7 shorter than #153 and needs no tolerance.

## R1b: finest mesh
- M=65536, T=14.3187373 = 143187373/10000000: Newton |F| 9.4e-15 (11 its); Krawczyk r=1e-14: max|K-c| 6.6e-16, |F(centre)| 1.2e-28,
  cond 1.8e5, Re(h2 conj h1^2) <= -0.99999998: EXISTS. => T_min,exact <= 14.3187373 (5.2e-8 above #90's PMP estimate 14.318737248575).
- Rigorous bracket (with #90's lower bound): 14.3175 < T_min,exact <= 14.3187373.

## R3: clean replay
- ./replay: fresh copies of code + pmp_best.txt (sha256 in inputs.sha256); newton 32768 @14.3187375 -> krawczyk -> verify_full.
- Package re-run: every proof/outputs/*.txt is produced by running this package/code on this package inputs.

## Package
- this package: README.md, issue_draft.md (not posted), submission/pulse.json (16384 seg, T=7159369/500000), proof/, code/.
- R3 result: replay pulse_32768.json byte-identical (sha256 prefix e8e22a1941b5) to the original n32768_87375.json; replay Krawczyk and
  full-model outputs identical. All proof/outputs/*.txt regenerated from package code + package inputs; all four Krawczyk runs EXISTS.
