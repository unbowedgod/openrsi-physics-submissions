# P33 (three-body-periodic-orbits-v2): work log

## 2026-12-11: setup and saturation check

- Catalog entry (data/commons.json, no 33): goal is a computer-assisted KAM proof (existence, two elliptic
  pairs, nonresonance to order 4, nonzero twist) for a planar equal-mass zero-AM orbit whose syzygy root is
  not the figure-eight's 123; ideally a choreography.
- Scoring (data/tasks.json, field `scoring`): L0 existence only = 0; L1 existence+topology = 0.67;
  L2 full KAM, root 123 (figure-eight) = 3.33; **L3 full KAM, other root, k=3 = 50**; L4 other-root
  choreography = 100.
- Benchmark results (tasks.json `models`): 23 runs, best L2 (all submitted the figure-eight itself).
- Checker revisions (data/site.json): the DeepMind red team tried Moth I and Butterfly III (interval division
  by zero) and Moth II (2400 s CPU limit) in the published fixed-step (h=1/64) CAPD verifier.
  "L3 attainability in general remains open."
- Setup review PDF (github OpenRSI-Foundation/openphysics-bench reviews/three-body-periodic-orbits-v2):
  section q3=0 of the reduced 3-dof Hamiltonian (q1=|x|, (q2,q3)=y in x-frame, x=r_b-r_a, y=r_c-r_a),
  start point (2,1,0,-vx,2vx,2vy), KAM criterion = 2 distinct elliptic pairs + nonresonance
  k1 w1 + k2 w2 != 0 mod 2pi for 0<|k|<=4 + nonzero 2x2 twist determinant. Limits tau<=16, T<=32.
- Tracker: `gh issue list ... --search "three-body" / "choreography" / "KAM" / "Problem 33"` gives
  no Problem 33 issue. Not saturated.
- HF task package: gated (401); `files` path returns 404 on main. No checker available locally.

## Candidate choice

Hristov, Hristova, Tanikawa, arXiv:2510.22802, data site https://db2.fmi.uni-sofia.bg/3bodystab971/
(971 linearly stable ICs, 100 digits, stability angles, syzygy words). Short-period non-213 roots:
- #2 Moth I: T=14.8943, nu=(0.49188, 0.15901), word 2132123123123213 (16, primitive).
- #3 Butterfly III: T=13.8671, nu2=0.00174 (near 1:1).
- #4 Moth II: T=28.669, nu=(0.108, 0.0886).
- #5: T=20.749, nu2=0.00134.
Chosen: Moth I (best resonance margins: min |k.nu - n| over |k|<=4 is about 0.0149, from nu1-3nu2).
Dmitrasinovic et al. arXiv:1705.03728 Table II lists Moth I as linearly stable (0.159013, 0.491881).

## R1: rigorous integrator (kam3b.py)

- Own Arb (python-flint 0.9.0) jet-Taylor integrator in relative coordinates (x, y, u = 2Px+Py, w = Px+2Py),
  4-variable jets of degree N (N = 3 gives 35 monomials). Per step: Taylor coefficients by second-order
  Picard iteration on arb_series; complex a-priori box Z with Y0 + D(0,R) F(Z) inside int Z; Cauchy tail
  sup|Z-Y0| q^(p+1)/(1-q) (and derivative tails). Syzygy roots per step certified (interval cross(x,y), its
  derivative, bisection); middle-body letter certified from x.y vs 0 and |x|^2.
- Section crossing: fresh step at the approximate root, interval Newton for the crossing time, jet-Newton
  for the crossing-time jet, per-derivative tail bounds.
- Whole-period integration fails from wrapping (radius 1e-21 -> 0.8 by t = 8). Fix: 16 syzygy-to-syzygy
  segments (multiple shooting). Segment norms 1.1-15.5, product norm 15.6 vs abs-product norm 1.4e9.

## R1: segment chain and centres

- seg0.py (prec 192, p 40, q 1/4, N = 0): certified syzygy word 2132123123123213 (= Hristov's word),
  period enclosure [14.89430517504212372267 +- 4.4e-21], min pair distance 0.0795, closure error 1e-28.
- lin1.py (N = 1, midpoints): DP of the full return map has eigenvalues on the unit circle with
  nu = 0.4918813054, 0.1590129389 (matches Hristov's angles); symplectic defect 3.9e-14.
- moth1_setup.json: exact dyadic E = 3(vx^2+vy^2) - 5/2 (vx, vy from Hristov #2) and 16 exact centres.
- points_hp.py (prec 256, p 64, q 1/4, N = 0): image radii <= 2.2e-34; residual max|P_i(z_i) - z_{i+1}|
  1.3e-28 -> one Newton step (refine.py, float Jacobians from lin1) -> 4.3e-44. ||DF^-1||_inf = 6.3e3.
  Old centres/points kept in moth1_setup_v0.json and runs_v0/.
- jetruns.py (prec 192, p 40, q 1/4, N = 3, eps = 2^-96 boxes): 3 processes, in progress.
- jetruns.py finished 01:40 (16 segments, 405-676 s each, 215-355 steps). Max radii by degree over all
  segments: const 5.7e-20, linear 6.1e-17, quadratic 2.8e-14, cubic 1.4e-11.

## R1 result: prove.py (prove_192.log, proof_report.json)

- Syzygy word 2132123123123213 (certified per segment), period [14.894305175042123723 +- 3.4e-19].
- Krawczyk (64-dim parallel shooting, eps = 2^-96 = 1.26e-29): |K(X) - Zc| <= 5.0e-32, K(X) in int X. Unique
  periodic orbit at energy E in the box; z1* = (2, 1, -0.4644451728180666818221407827, 0.9288903456361333636442815654)
  to about 1e-30.
- Composite 3-jet (exact midpoint composition plus telescoping error): radii 4.3e-15 / 1.4e-11 / 5.0e-8 by degree
  (the crude chain bound alone would give 5.4e-9 / 1.3e-5 / 2.5e-2).
- DP: symplectic defect encloses 0. trace -0.9152926480370(+-3e-14), s2 -0.1613963446554(+-6e-14),
  mu1 = -1.9973984152796(+-6e-14), mu2 = 1.0821057672426(+-4e-14): two distinct elliptic pairs.
  nu1 = 0.4918813053660, nu2 = 0.15901293890376.
- Nonresonance |k1|+|k2| <= 4: certified, min distance to Z = 0.014842 at k = (-1, 3).
- BNF order 3 in the eigenbasis (adjugate eigenvectors): Re d_jl all contain 0. Twist Im(d) =
  [[-3.6639493, -38121.054], [-15.037178, -40776.828]], det = -423828.8 +- 0.035: NONZERO.
  Invariant normalisation tau_jl/kappa_l (kappa_l = Im v_l^T J conj v_l, both Krein signs +):
  [[-62.445559, -256.28219], [-256.28219, -274.13657]], symmetric (difference encloses 0, +-3e-6),
  det = -48561.95 +- 0.002.
- KAM criterion of the task (Kapela-Simo 2017 Sec. 5) satisfied for Moth I.

## R2: red team

- r2_float.py: independent code path. scipy DOP853 (rtol 1e-13) in inertial Cartesian coordinates, own
  section projection, own reduction, fixed point by Newton from Hristov's IC (|F| 5.7e-14), 3-jet by a
  degree-6 least-squares fit on 700 points, normal form via the closed formula cubic = C3 + DQ.h2
  (not the composition used in prove.py).
  * h = 2e-3: nu = (0.49188131, 0.15901293); tau/kappa = [[-62.4463, -256.379], [-256.246, -273.889]];
    det -4.8593e4.
  * h = 1e-3: nu = (0.49188131, 0.15901294); tau/kappa = [[-62.4457, -256.289], [-256.281, -274.124]];
    det -4.8564e4. Both Krein signs +.
  * Float DP agrees with the rigorous DP to about 1e-8 (entries listed in both logs).
  Agreement with the rigorous normalised twist: about 1e-4 relative (h = 1e-3). Symmetry of the normalised
  twist (a property of the true map that prove.py does not impose) holds in both.
- Attack points checked:
  * chart switching between segments (middle body changes 2 -> 1 -> 3 ...): the float run never switches
    charts and still reproduces DP and twist, so the rigorous composition is the true return map;
  * start balls: centres are 313-bit dyadics, rounded at 192/256 bits; every run's start ball encloses the
    exact centre (checked at 2048 bits in prove.py), and the jet boxes are arb(z, eps) supersets of X_i;
  * eigenvalue-1 / order-2,3 resonance denominators: all certified nonzero (nonresonance to order 4);
  * Re d_jl containing 0 and the normalised symmetry are true-value identities used as consistency checks.
- R2 tail stress tests:
  * r2_steptail.py (single Taylor step, where the tail bound is the whole radius; reference = order-40
    multi-step integration to the same time): N = 0, p = 6, q = 0.5 (16 segment starts), N = 0, p = 4,
    q = 0.8 and N = 3, p = 8, q = 0.5 (4 starts each including the close-approach segments 2, 5): every
    low-order ball contains the reference; true error / tail bound <= 8e-6 (the Cauchy bound is valid and
    conservative). The tail formula itself was re-derived by hand: sum_{k>p} k^(m) r^(k-m) <=
    (p+1+m)^m m! r^(p+1-m)/(1-r)^(m+1) (factor-by-factor comparison with sum_j C(j+m,m) r^j).
  * r2_tails.py (whole segment at low order): seg 2, N = 3, p = 16, q = 0.33 overlaps the R1 jets everywhere.
    More aggressive settings (p = 12, q = 0.4; p = 8, q = 0.5) stop with "interval Newton for crossing failed",
    "apriori failed" or an assertion in final_crossing: refusal to certify, never a wrong enclosure.

## R3: clean replay (work/P33/r3, fresh copy of the package files, different parameters)

- points_hp.py 256 72 0.2 (first attempt at 224/56/0.25 gave radii 2.8e-30, too wide for the 2^-96 box; redone),
  jetruns.py 160 32 0.18 -96 (3 processes, 01:41-02:20; 5 976 Taylor steps in total vs 4 308 in R1).
- prove.py 192 on the replay data: Krawczyk |K(X)-Zc| <= 5.6e-42; mu1 = -1.9973984152796(+-7e-14),
  mu2 = 1.0821057672426(+-5e-14); nonresonance margin 0.014842 at (-1, 3); det Im(d) = -423828.8 +- 0.040;
  normalised twist identical to R1 to 6-7 digits, symmetric; KAM criterion satisfied.
- R1 vs R3: all 16 x 4 x 35 jet coefficients and all point images overlap (r1_r3_overlap.log).
- prove.py now also checks (at 2048 bits) that every point/jet run started from a ball containing the exact
  stored centre and energy (the 313-bit centres are rounded at 160-256 bits; rigour is unaffected because
  Arb keeps the rounding in the radius).

## Verdict

Moth I is KAM stable (task criterion) by a rigorous computer-assisted proof: existence (Krawczyk), syzygy word
2132123123123213 (root not 123, k = 3), two distinct elliptic pairs, nonresonance to order 4, nonzero twist.
L3-type result of the task ladder, verified by our own Arb verifier; the official checker is gated (401) and,
per site.json, its fixed-step version failed on Moth I. Package: submissions/P33/.

## 2026-12-11 referee fix-ups
Referee verdict SOUND. Reworded the distance bound (numerical, not certified), the L3 wording (not checker-certified), the k = 3 label and novelty (KAM step only). Added referee_report.md and noted the missing r < 1 guard in kam3b.py. Code unchanged.
