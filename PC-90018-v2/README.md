# PC-90018 v2: certified upper bound t_c < 2500/1589 = 1.57332 for the 1D inverse-square Ising chain

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/524

**Result (computer-assisted, rigorous).** For the chain of PC-90018 (H/(k_B T) = -K sum_{i>j} s_i s_j/(i-j)^2, t = 1/K),
the zero-field critical coupling satisfies **K_c = beta_c > 1589/2500 = 0.6356**, so **t_c < 2500/1589 = 1.573317...**

With the order-side bound of Douglas-Mghirbi, posted (Zenodo preprint 24665146 v2.0.0), Theorem B.1: beta_c < 11544/7225,
the certified bracket is

    0.62587 < 7225/11544 < t_c < 2500/1589 = 1.57332.

| | certified K_c > | t_c < |
|---|---|---|
| Douglas-Mghirbi, Thm B.1, posted (Zenodo preprint 24665146 v2.0.0) | 631/1000 | 1.584786 |
| our v1 (3 tails, R = 11) | 632/1000 | 1.582278 |
| this v2, certificate B (4 tails, R = 8) | 635/1000 | 1.574803 |
| **this v2, certificate A (5 tails, R = 5)** | **1589/2500 = 0.6356** | **1.573317** |

Certificate A is the headline; certificate B is a second certificate (different R and tail fit, same method and code) at a
slightly lower coupling (implied by A, kept because it was checked first and is cheaper to replay). This is still a partial
result: the problem asks for an interval of width at most 0.006, and the order side (t_c > 0.626) is unchanged. Numerical
estimates for comparison (not bounds): Tower et al. Tc_RG = 1.557(3), Tc_MC = 1.544(3), Thouless-jump matching 1.5228(9).

**Referee.** An independent adversarial referee returned the verdict SOUND (referee_report.md): it rederived the k-tail
lemmas, rebuilt q_i, a_i, the missing mass, delta and the minorant exactly, reran the checked Collatz pass in a third
implementation (exact-fraction matrices, outward input enclosures; success for A and B, margins 4.7254e-8 and 1.7937e-8)
with a negative control that fails as it should, and matched cert2.py's operator against a plain finite-range transfer
matrix for k = 2 and k = 5 to within the dropped-range bound.

## Method

Proof chain, unchanged from v1 and from Douglas-Mghirbi Appendix B.2 (their Lemma B.GHS, Lemma B.cone, Prop. B.lower):
GHS comparison with a translation-invariant minorant G <= J, the missing coupling mass turned into a field
tau u with tau >= 2 beta sum_r (J_r - G_r); a transfer operator for G on (last R spins) x (one polynomial coordinate per
exponential tail), truncated to a finite nonnegative matrix with cone error delta; outward Collatz bounds on its Perron
root at fields H = tau u and H + s0; the ACCN / Duminil-Copin-Garban-Tassion jump inequality 2 beta m^2 >= 1. If the
secant of the reference pressure is below u and 2 beta u^2 < 1, then m(beta) = 0; all inequalities are strict and
continuous in beta, so beta_c > beta.

What changed from v1:

1. **More tails at a shorter exact range.** A float survey (log.md) showed that the method's threshold depends on both
   the exact range R and the missing mass, and that one more exponential tail buys far more than a few more exact
   distances at the same matrix size. Probe thresholds (float, no proof burden): R=11 k=3 about 0.6324; R=6 k=4 0.6342;
   R=7 k=4 0.6345; R=8 k=4 0.6352; R=3 k=5 0.6332; R=4 k=5 0.6347; R=5 k=5 0.6360.
2. **Jointly fitted decay rates.** For each (R, k) the decay rates c_i were chosen by Nelder-Mead on log c, each step
   solving the weight LP of v1 (maximize captured mass subject to G_r <= 1/r^2). design.py only proposes numbers; the
   certificate checks the minorant exactly.
3. **Degrees from a truncation budget.** Each P_i is the least degree with delta_i <= 1e-9; delta enters only as the
   factor 1/(1 - delta) in the final test.
4. **Faster trial vectors** (no proof burden): a numba kernel (kern2.py) and a Krylov-Schur solver (ks.py) replace
   ARPACK, whose own overhead was about 0.8 s per step at 1e7 states.

The k-tail statements (the paper's arguments run coordinatewise; v1 README wrote them for k = 3):
- Minorant: G_r = 1/r^2 for r <= R and G_r = sum_i a_i q_i^(r-R-1) for r > R. Checked in exact rationals for
  R < r <= M, M the first integer with q_i <= (M/(M+1))^2 for every i; beyond M each a_i q_i^(r-R-1) r^2 is
  nonincreasing, so G_r r^2 <= G_M M^2 <= 1.
- Transfer: y_i = (1 + x_i)/2, x_i = (1 - q_i) sum_k q_i^k s_(R+1+k); tail field sum_i b_i e (2 y_i - 1),
  b_i = beta a_i/(1 - q_i); gauge prod_i exp(2 b_i y_i/(1 - q_i)); A_i = 4 b_i/(1 - q_i); B = sum_i b_i.
- Cone: nonnegative coefficients with d_i f <= A_i f coefficientwise for every i. Multiplying by exp(s y_i), s >= 0, has
  nonnegative coefficients, so it keeps the bounds in the other coordinates; T preserves the cone.
  The substitution step is valid too: y_j -> q_j y_j + (1 - q_j) d has nonnegative coefficients, so it maps the bound A_j
  to q_j A_j in every coordinate at once, and the factor exp(s y_i), s <= 4 b_i, then raises coordinate i only, to at
  most q_i A_i + 4 b_i = A_i.
- Truncation: delete monomials with any exponent j_i > P_i. The deleted part is at most sum_i delta_i f on [0,1]^k with
  delta_i = A_i^(P_i+1)/((P_i+1)! (1 - A_i/(P_i+2))), so (1 - delta) T f <= S f <= T f with delta = sum_i delta_i.
- Primitivity: the (d,e) = (1,+) matrix is a Kronecker product of k strictly positive matrices; all diagonals are positive.
- Arithmetic: each term of each checked output entry passes through at most k + 1 multiplications, sum_i (P_i + 1) + 2
  additions and one division; cert2.py inflates by GAMMA^(k+1) UNIT^(2(k+1) + sum_i (P_i+1) + 3), the v1 bound at k = 3.
  The lower factor 1/INFL (cert2.py:140) is valid because round-to-nearest errs by at most u/(1+u) (u = 2^-53), so each
  rounding gives fl(x) >= x/(1+u), whereas the cruder model |eps| <= u would give only (1-u)^n.

## Certificate A (submission/r5k5_6356.json): beta_c > 1589/2500

R = 5, beta = 1589/2500, u = 110867/125000, s0 = 1/20000. Tails (c = -log q, a, degree), q and a rounded down to
multiples of 2^-100, all checks on those exact rationals:

| c | a | P | A_i | delta_i |
|---|---|---|---|---|
| 0.19982 | 0.0122635 | 12 | 0.950 | 8.9e-11 |
| 0.53666 | 0.0112857 | 6 | 0.166 | 7.1e-10 |
| 0.06773 | 0.00352849 | 16 | 2.092 | 8.9e-10 |
| 0.01923 | 0.000451188 | 20 | 3.162 | 7.2e-10 |
| 0.0039 | 0.0000272306 | 25 | 4.569 | 4.3e-10 |

Matrix size 2^5 x 13 x 7 x 17 x 21 x 26 = 27.0M. Missing mass (upper) 0.00187441 (paper: 0.00985, v1: 0.00448),
field H = 0.00211335, delta = 2.85e-9, minorant checked exactly to r = 513. Outcome: secant upper bound 0.885990 < u =
0.886936; exact margin 4.73e-8 in the ratio test; 1 - 2 beta u^2 = 69706179/19531250000000 > 0. Hence m(1589/2500) = 0
and beta_c > 1589/2500.

## Certificate B (submission/r8k4_635.json): beta_c > 635/1000

R = 8, beta = 635/1000, u = 177471/200000, s0 = 1/20000:

| c | a | P | A_i | delta_i |
|---|---|---|---|---|
| 0.10175 | 0.00481155 | 13 | 1.306 | 5.3e-10 |
| 0.30861 | 0.00639810 | 7 | 0.230 | 2.0e-10 |
| 0.02875 | 0.000879291 | 19 | 2.781 | 3.6e-10 |
| 0.00577 | 0.0000579652 | 25 | 4.448 | 2.1e-10 |

Matrix size 2^8 x 14 x 8 x 20 x 26 = 14.9M. Missing mass (upper) 0.00258142, field H = 0.00290911, delta = 1.30e-9,
minorant checked exactly to r = 347. Outcome: secant upper bound 0.886996 < u = 0.887355; exact margin 1.79e-8;
1 - 2 beta u^2 = 13608193/4000000000000 > 0.

## Checks (check_output.txt)

Implementation 1 is cert2.py (v1 cert.py with the k-tail rounding count and faster trial vectors). Implementation 2 is
redteam2.py (v1 redteam.py, written separately: explicit polynomial algebra, explicit spin energy, tighter tail-sum bound,
per-operation outward rounding with no BLAS in the checked pass; the only v2 change is the exact-minorant range, which v1
fixed at 400 and slower tails exceed). Its start vectors come from rt_trial.py at its own field (no proof burden).

Certificate A:
- R1, cert2.py first run (cold start): computed both checked Collatz brackets, lambda(H) in [1.1480948267188034,
  1.1480948268086273], lambda(H + s0) in [1.148145684557623, 1.1481456846574198], then stopped while formatting the
  record: str() of the exact delta (a fraction with more than 4300 digits) hit Python's default integer-printing limit.
  The fix, sys.set_int_max_str_digits(0), affects printing only. This run printed no verdict and is not counted.
- R2, redteam2.py (start vectors from rt_trial.py): exact checks passed (delta 2.848e-9, missing 0.00187438), lambda(H')
  in [1.1480947925752707, 1.1480947926738407], lambda(H' + s0) in [1.1481456503274825, 1.1481456504265488] (one
  checked iteration per field; H' is its own, slightly smaller field), success, margin 4.7329e-8, secant 0.8859895.
  A first attempt passed field 0 with the same bracket and then died on a machine-wide memory shortage; the rerun
  above is complete.
- R3, clean replay of the final packaged cert2.py in a fresh folder (start vectors from R1; every checked step
  recomputed): success, lambda(H) in [1.1480948267382582, 1.1480948268052018], lambda(H + s0) in [1.1481456845737166,
  1.1481456846103213], margin 4.7312e-8, secant 0.8859898. submission/r5k5_6356.cert.json is that run's record; its
  program_sha256 matches the packaged cert2.py.

Certificate B:
- R1, cert2.py first run: success, lambda(H) in [1.102889619434247, 1.102889619436229], lambda(H + s0) in
  [1.1029385320298992, 1.1029385320318947], margin 1.7937e-8.
- R2, redteam2.py: success, margin 1.7954e-8.
- R3, clean replay in a fresh folder: success, margin 1.7938e-8 with the earlier cert2.py, and again with the final
  packaged cert2.py (the two later changes touch only trial-vector restarts and record printing): success, lambda(H) in
  [1.1028896194352316, 1.1028896194367812], lambda(H + s0) in [1.102938532030588, 1.1029385320322618], margin 1.7938e-8.
  submission/r8k4_635.cert.json is that last run's record; its program_sha256 matches the packaged cert2.py.

## Could the other side (t_c > 0.62587) move?

It rests on Douglas-Mghirbi Lemmas B.recursion and B.iteration (overlap renormalization of FK blocks) and the seed
Lemma B.seed. The joining step needs gamma > 3/4 and s = 2 beta gamma^2 > 1, so that route can never certify order below
beta about 0.889 (t about 1.125), far from the true value. The cheapest tightening the restatement allows is to use the exact
end-segment cost f(nu) instead of its integral lower bound C_phi (the proof bounds U_phi below by f(nu) first). A float
rescan (submission/upscan.py) reproduces their margins (0.004345 with C_phi, 0.025771 with f(nu)); re-choosing eps at its
required value, the margin falls by about 44 per unit of beta, so beta_+ could drop only to about 1.5972
(t_c > 0.62610 instead of 0.62587). We did not certify that change.

## What else was tried

- Larger R at k = 3 or 4 (R = 12, 13) doubles the matrix per step and, by the survey, gains less than one more tail at
  smaller R.
- A smaller secant step s0: the secant exceeds the derivative by about chi s0/2 with chi about 8.4, but shrinking s0
  needs delta to shrink in proportion, so the net gain is at most about 1e-4 in beta. Not used.

## Reproduce (Python 3.11, numpy, scipy, numba)

    python -I cert2.py r5k5_6356.json                 # certificate A: ~35 min cold on 6 threads (env NCV=7, WIDTH=1e-10)
    python -I rt_trial.py r5k5_6356.json r5k5_6356_trialIDX.npy   # red-team start vectors (no proof burden)
    python -I redteam2.py r5k5_6356.json r5k5_6356_rt_trialIDX.npy
    python -I cert2.py r8k4_635.json                  # certificate B: ~25 min on 6 threads (env NCV=7)
    python design.py 5 0.19982,0.53666,0.06773,0.01923,0.0039   # the LP that proposed the weights
    python mkspec.py out.json 5 1589/2500 0.19982,0.53666,0.06773,0.01923,0.0039 1e-9   # rebuilds the spec
    NT=6 DT=1e-6 python fastprobe.py 5 0.6345 0.19982,0.53666,0.06773,0.01923,0.0039   # float probe (survey)

cert2.py takes an optional second argument, a start-vector pattern with IDX (as in R3); start vectors carry no proof
burden. Trial vectors (120-216 MB each) are not included.

## Sources used

- S. Douglas, N. Mghirbi, "Which critical temperatures are computable? ...", v2.0.0, Zenodo 24665146 (2026),
  https://zenodo.org/records/24665146 , Appendix B and programs at https://github.com/Apsiape/critical-temperatures
  (paper/programs-bracket). All imported theorems are theirs (Props. B.2, B.3, Lemmas B.4, B.6, and the order side).
- Our v1 package for PC-90018 (t_c < 1000/632), whose cert.py and redteam.py these programs extend.
- O. Tower et al., Phys. Rev. E 114, 044128 (2026), for the numerical comparison only.
- Related work: physics-commons issue #174 (PC-90018) lists Monroe 1994 (t_c <= 1/0.61128 = 1.6359, weaker) and
  numerical estimates, but does not cite Douglas & Mghirbi. The current rigorous record is Douglas & Mghirbi,
  t_c < 1000/631 = 1.584786, posted (Zenodo preprint 24665146 v2.0.0). This submission is PARTIAL: the width target
  0.006 is not reached, and the lower bound is unchanged at 0.62587.
- Imported refereed results as cited by Douglas-Mghirbi: Duminil-Copin-Garban-Tassion (jump), Lebowitz (GHS). We did
  not reopen those papers.
