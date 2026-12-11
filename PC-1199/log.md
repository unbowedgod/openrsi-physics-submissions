# PC-1199 (and PC-1200) work log

Claim folder for PC-1199 "Uniform-in-time positive spectral gap of the dual transfer matrix in the
self-dual kicked Ising model" and PC-1200 "Heisenberg-time level repulsion / SFF saturation in the
kicked Ising chain". Both problems are handled from this one folder.

All times ET.

## 2026-12-11 setup
- join.txt re-fetched; byte-identical to cache/join_fresh.txt. Following steps 2-5 only (never step 6).
- Catalog entries read from cache/founding_fresh.json (PC-001199, PC-001200).
- Auditor (work/TRACTABLE-FOLLOWUP/ranking.md, rank 5): "Certified gaps / unimodular counts of the dual
  transfer matrix for small t. Easy, but only finite-t evidence for a uniform-in-t statement." P=0.8, V=1.
- AUDIT-QUANT report b17: both STILL-OPEN (medium).
- Tracker (public GitHub search API, repo:OpenRSI-Foundation/physics-commons): query "1199" -> 0 issues;
  query "1200" -> 2 issues (#42 Problem 40, #181 PC-506), both unrelated (number match only).
  No prior submission on PC-1199 or PC-1200.

## Sources opened (arXiv e-print sources downloaded to a scratch dir, read as LaTeX)
- BKP: Bertini, Kos, Prosen, "Exact Spectral Form Factor in a Minimal Model of Many-Body Quantum
  Chaos", arXiv:1805.00931 (PRL 121, 264101 (2018)). Definitions used: T = (U~_KI x U~_KI^*) O_sigma,
  O_sigma = exp[-(sigma^2/2)(M_z x 1 - 1 x M_z)^2], M_a = sum_tau sigma^a_tau; Prop. 1 (|lambda|<=1,
  unimodular eigenvalues semisimple); Prop. 2 (unimodular eigvecs <=> [A,M_a]=0 and U A U^+ = e^{i phi} A
  with U = exp[i pi/4 sum (s^z s^z - 1)]); Table I (# of eigenvalues +1/-1 for t<=17, power method);
  Fig. 3 (gap, power method: "start with a random vector, make it orthogonal to +-1 sectors and look
  how the norm shrinks"): left panel hbar=0, t=9..15, sigma in [0,0.8]; right panel t=13,
  hbar in {0,0.1,0.3,0.6,0.9,1.2}. SM: explicit extra eigenvectors Z (even t), Z' (t=8), Z'' (t=10),
  phi=pi pairs (t=6, t=10).
- FBP: Flack, Bertini, Prosen, arXiv:2009.03199 (PRR 2, 043403 (2020)). Sec. on the first moment:
  "following [BKP], we assume that the spectral gap ... remains finite for all times. This is confirmed
  by exact diagonalisation of T for small times" (their Fig. 6(a) is for the FIRST-moment matrix
  T = U~ exp(-sigma/2 M_z^2), t=8..22; Fig. 6(b) for T_4). The second-moment gap of PC-1199 is the BKP one.
- 2012.12254 (Bertini-Kos-Prosen CMP 2021) source downloaded, title checked only.

## What "gap" means here (pinned)
Delta(t;sigma,hbar) = 1 - max{|lambda| : lambda in spec(T), |lambda| < 1} (BKP eq. after (14)).
Unimodular eigenvalues are exactly +-1 and their eigenvectors do not depend on sigma or hbar (BKP Prop 2).
Symmetries used: T commutes with Pi x 1, 1 x Pi^*, R x 1, 1 x R^* separately (left/right dihedral
actions), because Pi, R commute with U~_KI and with M_z. So T = sum over pairs of D_t sectors of blocks
T_{l1,l2} = (W_l1 x conj W_l2) diag(o), o = exp(-2 sigma^2 q^2), 2q = magnetization difference.
The antilinear map a -> a^+ sends block (l1,l2) to (l2,l1): conjugate spectra. hbar -> -hbar and
hbar -> hbar + pi are symmetries (spin flip; global phase), so hbar in [0, pi/2] suffices.

## Method (certification), 2026-12-11 morning
Code: code/kim_cert.py (blocks, disc arithmetic, Gershgorin), code/exact_ops.py (exact eigen-operators),
code/run_point.py (one parameter point), code/run_grid.py (checkpointed grid), code/check_full.py and
code/num_gap.py (independent constructions, numerics only).
1. Sector bases V_l of (C^2)^{x t} for every D_t irrep label l (k=0 R=+-1; 0<k<t/2 momentum k; k=t/2 R=+-1),
   entries from mpmath (60 digits) rounded, with a radius per entry.
2. W = exp(-i pi/4 M_x) U exp(-i hbar M_z) on 2^t with entry radii; W_l = V_l^+ W V_l in disc arithmetic
   (midpoint-radius complex matrices; a-priori bound 4(n+2)u|A||B| for every float product, all radii
   inflated by 1+8(n+4)u, absolute slack 1e-290).
3. Block (l1,l2), l1 <= l2 (antilinear a -> a^+ gives the conjugate spectrum for (l2,l1); reflections give
   (+-k1, +-k2)). Certified matrix: the exactly similar T' = O^{1/2} (W_l1 x conj W_l2) O^{1/2}.
   (First version used T itself; at sigma >= 1 its eigenvector matrix has cond up to 1e86 because columns
   are graded by o = exp(-2 sigma^2 q^2); T' has cond ~1e2..1e7. Switched before the production grid.)
4. X = LAPACK eigenvectors of mid(T'), R = inv(X). Enclose C = R T' X and E = I - R X; eps = ||E||_inf < 1.
   X^{-1} T' X = (I-E)^{-1} C = C + F with ||F||_inf <= eps/(1-eps) ||C||_inf. Gershgorin discs of C + F.
   (Fallback, not needed so far after the switch to T': eigenvectors for the large eigenvalues plus an
   orthonormal basis of the small-eigenvalue invariant subspace, Feingold-Varga block Gershgorin with a
   Neumann-series resolvent bound from rigorous norms of C_SS^(2^j).)
5. Unimodular part: discs within 1e-6 of +1 / -1 must be isolated (all other discs have |z|+r below their
   |z|-r) and their number must equal the number of linearly independent EXACT eigen-operators in that
   block (exact_ops.py; checked in integer arithmetic: [A,M_x]=[A,M_z]=0, U A U = +-A  =>  T|A> = +-|A> for
   every sigma, hbar). Gershgorin's counting theorem then gives: the cluster eigenvalues are exactly +-1,
   every other eigenvalue has |lambda| <= rho_upper(block). Gap lower bound = 1 - max_blocks rho_upper.
   Gap upper bound: the connected component of the top disc contains >= 1 eigenvalue with
   |lambda| >= min(|c|-r) over the component.
6. Exact operators per block (BKP SM): sector projectors (identity in block (l,l)); Z = |psi><psi| (even t,
   psi = product of singlets on (tau, tau+t/2)); A+- = |psi+><psi-| (t=6, eigenvalue -1); Z' (t=8 triplet).
   Exact checks pass for t = 1..9 (log lines in exact_ops output). Totals reproduce BKP Table I:
   t=2..9: #(+1) = 2,5,7,9,13,14,18,18 and #(-1) = 0,0,0,0,2,0,0,0.

## Checks so far
- check_full.py (full 4^t matrix, bit 1 = up, factor order F U K, no symmetry) vs blocks at
  (sigma, hbar) = (0.5, 0.3): t=2..6 agree to < 1e-10 (gap 0.229999428927, 0.236495972871, 0.229999428927,
  0.284966977956, 0.212517235874); counts of +-1 eigenvalues agree.
- num_gap.py (translation-only blocks, numpy phases, ARPACK) agrees with the certified values at t=5..8
  to < 1e-13 (t=8, (0.5,0.3): 0.05706395197906).
- num_gap.py vs BKP Fig. 3 (left panel, t=9, hbar=0): sigma=0.5 -> 0.24345 (figure ~0.244),
  sigma=0.8 -> 0.23708 (figure ~0.237). The model matches the published one.
- Timing: LAPACK zgeev is ~single-threaded: n=1089 takes ~7 s; a t=8 point (28 blocks) ~4 min;
  a t=9 point (21 blocks up to n=3364) estimated ~45-60 min.

## Production runs (detached, PIDs in runs/pids.txt)
- 07:28 ET: 3 workers on runs/tasks_le8.txt (480 points: t=1..8; hbar=0 with sigma=0.05..0.80 step 0.05 and
  1.0,1.5,2.0,3.0; hbar in {0.1,0.3,0.6,0.9,1.2} with sigma=0.1..0.8 step 0.1) -> runs/cert_le8_w*.jsonl;
  1 worker on runs/tasks_t9.txt (t=9: sigma 0.6,0.4,0.8,0.2 at hbar=0; sigma 0.5 at hbar 0.3) -> cert_t9_w0.jsonl.
  (Two earlier launches were stopped by PID: a v1 run on the non-symmetrised T that crashed on a sigma>=1
  point, and a launch with the bare uv interpreter that lacks numpy. v1 outputs kept in runs/old_v1/, not used.)
- Observation: Delta(t=1) = Delta(t=3) = Delta(t=7) = 0.2364959728707 at (0.5, 0.3); Delta(2) = Delta(4) at
  (0.5,0.3). Large sigma: Delta -> 1 - 1/sqrt(2) = 0.2928932 at t=4,5 (sigma=1.5, 3.0).
- 07:59 ET: worker 2 died with numpy _ArrayMemoryError (a 6 MB allocation failed while other jobs on the
  machine held the RAM; err kept as runs/le8_w2_memoryerror.err). Only point (8, 0.8, 1.2) was missing; rerun
  by PID 70324 into the same file (08:15-08:16). Grid complete: 480/480 points, all certified.
- Grid facts: max interval width 1.0e-4 (most ~1e-9), max eps = ||I - R X|| 9.2e-5; every point certified by
  the plain point method on T' (no fallback needed).
- t=9, (sigma, hbar) = (0.6, 0): Delta in [0.241129703, 0.241129727] (2524 s; BKP Fig. 3 left panel shows ~0.241).

## Strong disorder: all sigma >= sigma0 and all hbar at once (code/kim_inf.py, code/run_inf.py)
Write T' = P_K A P_K + Delta, where K = {q = 0} (equal magnetisation), A = (W x conj W) at hbar = 0 restricted
to K (on K the hbar phase exp(-2 i hbar q) is 1 and O^{1/2} is 1). Entry by entry
T'_ij = w_i U0_ij phi_j w_j with w_i = exp(-sigma^2 q_i^2), |phi_j| = 1, U0 = W x conj W at hbar = 0, so with
v_i = 1 on K and v_i = exp(-sigma0^2 q_i^2) off K (q integer): |Delta_ij| <= |U0_ij| v_i v_j for every
sigma >= sigma0 and every hbar, and Delta vanishes on K x K. |U0| <= |W1| x |W2| (plus radii) is applied by
cheap matrix-vector products, never formed. Similarity S = diag(X, I) with X = eigenvectors of A_KK (or, when A_KK has an
ill-conditioned near-nilpotent part, eigenvectors of the large eigenvalues plus an orthonormal basis of the
complementary invariant subspace, Feingold-Varga block). K_perp rows are discs centred at 0 with radius from
the Delta bound. Same counting argument at +-1 as in step 5 (the exact eigen-operators live in K and do not
depend on sigma, hbar). Result: one certificate valid for the whole half-line sigma >= sigma0, every hbar.
- First t=10 attempt (08:15, PID 63868) showed rho_upper = 26860 in blocks (0,1)-(0,-1), (0,1)-(k,1), ...:
  A_KK there has a near-nilpotent part at 0, eigenvector matrix ill-conditioned, bound useless; and the
  "certified" flag did not test rho_upper < 1. Stopped by PID; kim_inf.py rewritten with the split fallback and
  the test rho_upper < 1. t=6 and t=8 re-certified identically after the rewrite.
- 08:30 ET: production run t=1..10 at sigma0=4 (shim 45460, real PID 67960) -> runs/cert_inf.jsonl.
  t=1..9 done in minutes, all certified; the formerly bad t=10 block (0,1)-(0,-1) now certifies
  rho in [0.6645991, 0.6646471] (split method).
- Lower sigma0: the disc radius cap for the +-1 clusters (default 1e-3) is only a sanity cap; any cap < 1 is
  rigorous because the clusters must also be disjoint from every other disc. With cap 0.1: sigma0 = 3
  certifies t = 4..8; sigma0 = 2.5 certifies t = 4..6 but not t = 7, 8 (K_perp discs too large). Production
  t=1..9 at sigma0 = 3 -> runs/cert_inf_s3.jsonl.

## R2 (independent construction, numerics) on the production results
- code/r2_compare.py (num_gap.py for every point; check_full.py, the full 4^t matrix, for t <= 5):
  479/479 grid points: num_gap inside the certified interval (tol 1e-9) at every point; full-matrix gap inside
  and +-1 counts equal at all 300 points with t <= 5. Max |num_gap - interval midpoint| = 4.2e-6 (the widest
  intervals). Rest (8, 0.8, 1.2) and t=9 points: runs/r2_rest.out.
- code/r2_inf.py: num_gap at (sigma0, 0), (sigma0, 0.7), (1.5 sigma0, 1.1), (3 sigma0, 0.3) must lie inside each
  strong-disorder interval -> runs/r2_inf.jsonl.

## R3 (clean replay)
- 08:3x ET: code copied to r3/code (fresh copy, current exact_ops.py), task list r3/runs/tasks_r3.txt = all
  420 grid points with t <= 7 plus (8,0.50,0), (8,0.05,0), (8,0.8,1.2), (8,3.0,0); real PID 57912.
  Note: exact_ops.py was simplified after the production grid started (generic singlet-pair operators
  |a><b| instead of the explicit Z and A+-); the operators span the same spaces, and R3 runs the new version,
  so R3 also checks that change.

## Results and checks after 08:30 ET
- Strong disorder, sigma0 = 4 (runs/cert_inf.jsonl): t = 1..10 all certified. t=10 (1434 s):
  Delta in [0.073219, 0.073231] for every sigma >= 4 and every hbar; #(+1) = 22, #(-1) = 2 (= BKP Table I).
  Table: results/strong_disorder.md.
- sigma0 = 3 with cluster cap 0.1 (runs/cert_inf_s3.jsonl): t = 1..8 certified; t = 9 NOT certified (the K_perp
  discs reach the unit circle: rho_upper = 3.1). Kept in the file and marked (NC) in the table.
- t=9 finite sigma: (0.4, 0) Delta in [0.215162956, 0.215163687] (2929 s). Workers for (0.8,0), (0.5,0.3), (0.2,0)
  running (PIDs 41504, 70552, 45348; a watcher stops 41504 and 70552 by PID after their point so they do not repeat).
- R2 grid finished: 479 + 2 points (incl. (8,0.8,1.2) and t=9 (0.6,0)), num_gap inside the certified interval at
  every point; full 4^t matrix (t <= 5, 300 points) inside and same +-1 counts.
- R2 strong disorder (code/r2_inf.py): num_gap at (sigma0,0), (sigma0,0.7), (1.5 sigma0,1.1), (3 sigma0,0.3) inside the
  certified interval for all t <= 10 at sigma0 = 4 (40/40) and all certified t <= 8 at sigma0 = 3 (32/32).
- R3 clean replay (fresh copy of the code in r3/code, current exact_ops.py): all 424 replayed grid points
  (t <= 7 full grid + 4 points at t = 8) certified, bounds and counts BIT-IDENTICAL to production; strong-disorder
  t = 1..9 at sigma0 = 4 replayed: bit-identical. (Same machine and libraries, so this checks reproducibility and
  the exact_ops rewrite, not platform independence.)
- Rank step margin (code/rank_margin.py, t <= 10): in exact_counts every computed singular value is either >= 0.915 or
  exactly absent (no value in (0, 1e-6]); with entry errors ~1e-13 (Weyl) the rank lower bound is safe by 12 orders.
  This step is floating point, not interval arithmetic; noted as such in the report.
- End-to-end model check (code/check_duality.py): E|Tr U^t|^2 for the ORIGINAL periodic L-site chain, computed
  exactly from the catalog's definition (|Tr U^t|^2 is a trigonometric polynomial in each h_j with |k| <= 2t; DFT on a
  (4t+1)^L grid gives its coefficients exactly, then E e^{ikh} = e^{ik hbar - sigma^2 k^2/2}), equals Tr(T^L) of the
  certified matrix to 4e-15 for t = 1..4, L = 3..5 (t=4: L = 3, 4), sigma = 0.7, hbar = 0.3, and for ALL FOUR sign
  choices (J, b) = (+-pi/4, +-pi/4). Why the signs do not matter: b -> -b is conjugation by prod sigma^z;
  (J, b, h) -> (-J, -b, -h) is complex conjugation (|Tr|^2 unchanged); h -> -h is conjugation by prod sigma^x and
  maps N(hbar, s^2) to N(-hbar, s^2). So every sign choice has the same K_bar(t, L) for all L, and two matrices with
  Tr A^L = Tr B^L for all large L have the same nonzero eigenvalues with multiplicity; the gap is the same.

## PC-1200: honest negative summary (no package)
Problem: the Heisenberg-scale form factor K(tau) = lim_{L->inf} 2^{-L} K_bar(floor(2^L tau), L) for fixed tau > 0
(prove the limit exists and evaluate it, e.g. show it equals the restricted symmetric-space RMT form factor).
- What the tools of this run can and cannot do. Everything here works at FIXED t: the dual matrix has dimension
  4^t, and its unimodular spectrum gives lim_{L->inf} K_bar(t, L). On the Heisenberg scale t ~ tau 2^L, so the
  matrix dimension is 4^(tau 2^L); the fixed-t limit is exactly the regime the problem excludes. The certified gap
  gives a rigorous FINITE-L statement, |K_bar(t, L) - #(+1) - (-1)^L #(-1)| <= (4^t - #) (1 - Delta)^L, which is
  informative only for L >~ t ln 4 / Delta (t = 10, sigma >= 4: L >~ 190), i.e. t << L, the opposite of t ~ 2^L.
- Direct numerics (exact diagonalisation of U for L <~ 14 and disorder sampling) can show the ramp bending over
  at small L but cannot establish the limit L -> inf or certify anything about K(tau). Not attempted: it would not
  be a contribution to the stated problem, and FBP 2020 is the published numerical comparison (I read only its
  first-moment section and Fig. 6 and do not cite it for anything else).
- No analytic route to the Heisenberg scale was found in this run.
- By-product (fixed t, so background to PC-1200 rather than progress on it): the unimodular counts of BKP Table I
  are now certified for every t <= 10, at all sigma > 0 and all hbar (certified at the grid points, constant in
  sigma, hbar by BKP Prop. 2; also certified directly for all sigma >= 4). With BKP Prop. 1 this gives rigorously
  lim_{L->inf} K_bar(t, L) = 2, 7, 13 + 2(-1)^L, 18, 22 + 2(-1)^L for t = 2, 4, 6, 8, 10 (odd t: BKP's proved values
  2t-1 for t <= 5 and 2t for t >= 7, reproduced: 1, 5, 9, 14, 18 for t = 1, 3, 5, 7, 9).
  Side note on the catalog text of PC-1200: it says "for even t the value 2t + 1 is conjectured"; BKP state that
  conjecture only for even t > 11 (their eq. (Keven)), and the certified values at t = 6, 8, 10 differ from 2t + 1.
  This goes into the PC-1199 package notes; nothing is filed for PC-1200.
- Verdict PC-1200: NOT REACHED. No package.

## Packaging, 2026-12-11 12:40 ET (publishing session)
- The earlier session stopped after the last t = 9 worker (10:01 ET) and before package.py ran; no process was left.
  All 5 points of tasks_t9.txt are certified (cert_t9_w0: 0.6, 0.4, 0.8 at hbar 0; cert_t9b_w0: (0.5, 0.3);
  cert_t9c_w0: (0.2, 0)). Grid t <= 8: 480/480 certified, no duplicates.
- R2 for the four t = 9 points not yet compared ((0.2,0), (0.4,0), (0.5,0.3), (0.8,0)): code/r2_compare.py, num_gap
  inside the certified interval at all four (20-60 s each). R2 now covers all 485 certified points.
- REPORT.md placeholders filled (t = 9 count and intervals, the sigma = 0.8 Fig. 3 comparison); the R2 count corrected
  from 482 to 485. Tables rebuilt with summarize.py / summarize_inf.py, then package.py.
