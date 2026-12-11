# PC-2452 work log

Problem: PC-2452, existence of fixed points of the mass-renormalized iteration T
(Vlasov-Poisson / Einstein-Vlasov). Status partially_resolved; Lean milestone scope is the
flat disk of arXiv:1406.7163 Fig. 1 (Phi = A (E0-E)_+^0 (1-2|Lz|)_+^1, M=0.3, E0=-0.1).

## 2026-12-10 setup (times ET)
- Read audit note work/AUDIT-GRAV/tractable.md (PC-2452 entry) and catalog entry (cache/founding.json).
- join.txt read (steps 2-5 followed; step 6 never).
- GitHub search (public API, gh logged out): queries "2452", "PC-2452", "Vlasov-Poisson",
  "mass-preserving" on OpenRSI-Foundation/physics-commons -> 0 relevant issues. No prior submission.
- HF task package (OpenPhysics-Bench/physics-commons-tasks, tasks/PC-002452) is gated: no HF token
  on this machine, so the Lean checker could not be fetched or run.
- Sources opened: arXiv:2412.01544 v1 source (only version; src/paper.tex), arXiv:1406.7163 source
  (src/ar3/flatrot_rev.tex).

## Key reading of 2412.01544
- Normalization M=1, R=1, E0=-1, Phi=(E0-E)_+^k. D = {rho in L^p(B), p>3/2, radial, decreasing, mass 1}.
- rho~ = c_k (-1-U_rho)_+^{k+3/2}, c_k = 4 pi sqrt2 int_0^1 eta^k sqrt(1-eta) d eta.
- Thm 5.2: fixed point for -1<k<1/2 (Darbo); k<1/2 comes only from p>3/2 in the L^p bound.
- Observation (R1 target): a fixed point is rho = a psi^n, psi=-1-U, n=k+3/2, Delta psi = -4 pi a psi^n,
  psi(1)=0, psi'(1)=-1 -> exactly a Lane-Emden polytrope of index n scaled to radius 1 and mass 1.
  So existence for a given k <=> the regular Lane-Emden solution theta_n has a first zero xi_1.
  Then lambda = 1/(xi1 |theta'(xi1)|), a = xi1^2/(4 pi lambda^(n-1)), rho*(r) = a lambda^n theta(xi1 r)^n.
  rho* is bounded, continuous, decreasing -> in D for every p. Classical theory says xi_1<inf for n<5
  (k<7/2), but we certify it ourselves with interval arithmetic.
- Flat disk (1406.7163): Fig. 1 is k=0, l=1, Q=2, M=0.3, E0=-0.1. Remark (a) there names the Kalnajs
  disk ansatz. For Phi=(E0-E)_+^{-1/2} the 2D velocity integral is 4 pi (E0-U)_+^{1/2}, and the
  Maclaurin disk sigma0 sqrt(1-r^2/R^2) has quadratic in-plane potential, so it is an exact fixed
  point of the flat T (with R=3 pi M/(8|E0|)). Odd L_z factors (1+g(L_z)) do not change rho~, so
  rotating, L_z-dependent versions are fixed points too.

## R1 plan
1. src/r1_lohner.py: validated Taylor/Lohner (QR) integrator in arb (python-flint), state
   (theta, theta', n) with n an interval parameter; start from contraction-lemma enclosure at xi0;
   end-game bound past theta small; output xi1 and mass enclosures.
2. Points k in {-1/2 (sanity, xi1=pi), 0 (known range), 1/2, 1, 3/2, 2, 5/2, 3} and a covering of a
   continuous k-range by n-subintervals.
3. Flat disk: verify the Maclaurin potential from DLMF formulas + high-precision quadrature of the
   elliptic-integral potential (1406.7163 eq. UK).

## R1 results (2026-12-10)
- src/r1_lohner.py (python-flint 0.9.0 arb, 160-bit; Taylor order 14, QR-Lohner, state (theta, theta', n)).
  Bugs fixed on the way: step cap near xi=0 (Taylor radius ~ xi), Jacobian box must contain the centre,
  dyadic xi grid so t+h is exact, end-game applied at every step and intersected.
- Points (`python src/r1_lohner.py points`, 8 s) - xi1 / m1 = xi1^2|theta'(xi1)| enclosures:
  n=1 (k=-1/2): xi1 in [3.14159 +/- 3.6e-6] (contains pi), m1 [3.1416 +/- 2.3e-5] (=pi) SANITY OK
  n=1.5 (k=0): 3.6538 / 2.7141 ; n=2: 4.3529/2.4110 ; n=2.5: 5.3553/2.187 ; n=3: 6.89685/2.018236 ;
  n=3.5: 9.53581/1.890557 ; n=4: 14.9715/1.797230 ; n=4.5: 31.8365/1.73780. Agree with the classical
  Lane-Emden tables as I remember them (not a cited source; R2 recomputes independently).
- Range cover (`src/r1_cover.py`): n in [1, 4.9] in 41 pieces (56 s), n in [4.9, 4.97] in 8 pieces (82 s).
  Points n=4.98 (xi1 [876.3 +/- 0.064]), 4.99 ([1758 +/- 0.4]). So k in [-1/2, 3.47] certified as a continuum.
- Flat disk (src/r1_disk.py, mpmath 40 digits, out/r1_disk.json): closed-form Maclaurin potential (from DLMF
  10.22.19 Sonine + 10.22.56 Weber-Schafheitlin, opened at dlmf.nist.gov/10.22) matches eq. (UK) of
  1406.7163 to 3.8e-22 at 11 radii; exterior potential increasing; at M=0.3, E0=-0.1: R=3.5343, sigma0=0.011467,
  U(R)-E0=1e-34, max|T(S)-S| = 6.5e-24 (closed-form U) and 5.5e-23 (U from (UK)); rho~ for Phi(E)(1+sign Lz)
  equals rho~ for Phi(E) = 4 pi sqrt(E0-U) at r/R=.2,.5,.9 to all printed digits.

## R2 results
- src/r2_monotone.py (mpmath.iv, monotone-operator enclosure, no Taylor): certifies xi1<inf for
  n=1,1.5,2,2.5,3,3.5 (out/r2_monotone.jsonl) and n=4 with 8000 cells (xi1 in [14.446,15.542]); every
  enclosure overlaps R1's. n=4.5 FAILS (first-order gap amplified over [0,32]); not claimed by R2.
- n-interval version (src/r2_cover.py) running for n in [2,3], pieces of 0.05 (slow, ~2 min/piece).
- src/r2_checks.py (mpmath odefun + literal T of 2412.01544 by quadrature): for k=1/2,1,3/2,3:
  mass 1, U(1) = -1, max|T(rho*)-rho*|/rho*(0) <= 5e-16; xi1, m1, lam, rho_c agree with R1 to all digits.
  Disk potential by direct 2D polar quadrature (no elliptic K) = closed form at r=0,.3,.6,.9.
- Red-team verdict: no disagreement found.

## R3 and package (2026-12-10)
- Clean replay `python submission/src/replay.py` (638 s, 1 core): R1 10 points, R1 cover n in [1,4.97] in 49
  contiguous pieces, R2 7 points agree with R1, disk residual 6.5e-24 -> {"valid": true}. In check_output.txt,
  together with the R2 range cover n in [2,3] (21 pieces, all ok) and the R2 non-rigorous checks.
- Verdict: survives red team. Partial result (Theorems A and B in README); Lean milestone (1406.7163 Fig. 1) not
  addressed; Lean checker not run (gated HF package, no token). Nothing posted.
