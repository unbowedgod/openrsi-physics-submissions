# PC-6139 work log (Claude Code, Claude Opus 5.5)

## 2026-12-10 R1 — scoping
- Catalog entry read (data/commons_founding.json, live copy identical in substance): free-scale minimizers of
  zeta_d(S,a)/a - zeta_d(S,b)/b, a>b>d. Status partially_resolved, verification "lean"/scoped checker.
- GitHub: `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search 6139` -> no issues.
  Search "Lennard-Jones" -> one unrelated issue (#471).
- Sources opened:
  - arXiv:1504.01153 (Blanc–Lewin review) abstract.
  - arXiv:2104.09795v3 (Bétermin, computer-assisted, J. Phys. A 2023): full text. Proves (alpha,beta)=(12,6)
    and states (k,6), k=14..24 by a floating-point grid + second-derivative bound (no code published).
    Reduction: free-scale triangular optimality <=> Q_{a,b}(L)=(zeta_L(a)-zeta_A2(a))/(zeta_L(b)-zeta_A2(b)) > a/b
    for all unit-area L != A2. States Conjecture 1.3: for all s>2, A2 uniquely minimizes
    F_s(L) = -sum'(s log|p|+1)|p|^-s on unit-area lattices; conjecture => all pairs 2<b<a. Says it was proved in
    its ref [2, Thm 1.2.B.2] for 2<s<2(psi^-1(log pi)-1)~5.25 and "stays totally open for larger s";
    earlier Riemann-splitting method covered only certain small pairs (alpha<=8).
  - arXiv:2212.10727 (Luo–Wei): fixed-area classification for zeta(6,z)-b zeta(3,z), i.e. exponents (12,6) only;
    Remark 1.3 says the method "can be easily adopted" for general s1>s2>1, but no general theorem is stated.
  - arXiv:2611.19696 (Luo–Wei, 3D) abstract only.
- So proved planar free-scale pairs (as far as opened sources say): 2<b<a<=~5.25 (via Conj 1.3 on that range),
  (12,6), (k,6) k in {14,...,24}. Everything else open.
- Web search (extended) found no later general-exponent planar result. Bétermin's crystallization page needs a
  Google sign-in (not read).

## Numerics (explore*.py, floats, direct sums N=60)
- F_s(z)-F_s(rho) over the fundamental domain: >=0 for s<=14.8; NEGATIVE for s>=14.9 at a rhombic lattice on
  the arc |z|=1 (s=15: z=0.338+0.941i, diff -5.6e-3). Laplacian of F_s at rho changes sign near s~15.9
  (rho becomes a local max). => Conjecture 1.3 appears FALSE for s >~ 14.9 (first-order jump to a rhombic shape).
- Plan: (A) certify Conjecture 1.3 for s in [s0, S] with S~14.5 => triangular free-scale optimality for EVERY
  real pair with s0... combined with the cited small-s range, all 2<b<a<=S. (B) certify counterexamples to
  Conjecture 1.3 for s>=15. (C) sanity: certify (12,6) directly.

## Method (rigorous)
- sigma=s/2, q=|mz+n|^2/y, lambda=pi q. Ewald/Riemann splitting (dual of a unit-area planar lattice has the same
  q-multiset): pi^-sig Gamma(sig) E(z,sig) = 1/(sig-1)-1/sig + S(z,sig), S = sum' [U(sig,lam)+U(1-sig,lam)],
  U(a,lam)=int_1^inf t^(a-1) e^(-lam t) dt. With V=dU/da = int log t t^(a-1)e^(-lam t):
  F(z)-F(rho) = c(sig) * W,  c=pi^sig/Gamma(sig)>0,  W = A(sig) dS + sig dT,
  A = sig(log pi - psi(sig)) - 1, dS=S(z)-S(rho), T = sum'[V(sig,lam)-V(1-sig,lam)].
- Integrals by Arb rigorous quadrature (acb.integral) on [1,T] + explicit tail; lattice tail lambda>Lam0 bounded
  by counting N(lam)<=(2 sqrt(lam y/pi)+1)^2.
- Large y: direct row-0 formula + explicit bound on rows m!=0.
- Near rho: W(rho)=0, grad W(rho)=0 (order-3 stabilizer), interval Hessian positive definite on a box.

## R1 implementation (lat.py, cert2.py, cert3.py, cert4.py, largey.py, local.py, bnb.py)
- First attempt: interval params inside Arb quadrature -> huge overestimation (e^{-lam t} ball over long t-range).
  Fix 1: I_k(a,lam)=int_1^inf (log t)^k t^(a-1)e^(-lam t) is monotone (nondecr. in a, nonincr. in lam): exact ranges.
  Still too loose: the Ewald integrand combination A*U + sig*V cancels internally (A~-6 at sig=7).
- Final scheme (cert4.phi_box): 3rd-order Taylor model in (x,y,sig).
  value/gradient/Hessian at box centre from Ewald with thin inputs (sharp, checked vs finite differences:
  agreement to 1e-7..1e-9); third derivatives over the box from the direct sum in closed form
  (Faa di Bruno through L=log q) + rigorous polynomial tail (counting N(t)<=(2 sqrt(t)/r1+1)^2).
- largey.py: y>=2 handled analytically (row m=0 exact, rows m!=0 bounded; F(rho)<0). `largey.py 2.0 2.6 7.25`
  -> True (465 sigma-slabs of 0.01), worst lower bound 2.22 at sig in [2.6,2.61]. (Y=1.8 fails.)
- local.py: at rho, Phi=0 and grad=0 for every sig; Gershgorin mu on H(rho,sig) over slab, third-derivative M over
  N=[rho +- r]^2; positive on N\{rho} if r < 3 mu/M. r=0.01 ok up to sig 6.5; using r=0.005 everywhere.
- Bétermin's small-s threshold computed: 2(psi^-1(log pi)-1) = 5.256946... So start at s=5.2 (sig=2.6).
- Test slabs: [5.0,5.05] 220 boxes 52 s; [2.6,2.7] 309 boxes 67 s; [6.9,7.0] 340 boxes 80 s. All certified.
- Full run launched: sig in [2.6,4.9] (runs/main_a.jsonl) and [4.9,7.25] (runs/main_b.jsonl), slabs 0.1.

## Conjecture 1.3 counterexamples (counterex.py, Ewald, rigorous)
- F_s(z)-F_s(A2) < 0 certified at s=14.9 (z=0.3531+0.9356i, -5.566e-4 +- 3e-10), 15, 16, 18, 20, 24, 30;
  square lattice beats A2 for s=16,20,30.
- Hessian of F_s at rho: s=14: +9.56 I; s=15.8: +0.48 I; s=16: -0.665 I; s=18: -13.4 I; s=30: -105 I.
  => for s in {16,18,20,30} the triangular lattice is a strict local MAXIMUM of F_s. Conjecture 1.3 is false.
  (Does NOT contradict Bétermin's (k,6), k<=24 results: those need only g(a)>g(b), not monotonicity.)

## R2 red-team (r2_checks.py)
1. enumeration completeness vs brute force, 40 random boxes x 2 cutoffs: 0 misses.
2. Ewald Phi vs independent direct float sums (N=120), 25 random (x,y,s), s in [5.2,14.5]: max diff 5.5e-7
   (direct-sum truncation level).
3. Taylor-model enclosures contain direct-sum values at 48 random sample points: 0 misses.
4. direct-sum tail bounds exceed actual partial tails (k=0..4) by factors 4-10.
- sanity_12_6.py: min Q_{12,6} on grid = 2.946 > 2 (consistent with Bétermin Thm 1.1); Q -> ~3.06 near rho.

## R1 result: main run complete (runs/main_a.jsonl, runs/main_b.jsonl)
- 47 sigma-slabs covering [2.6, 7.25] (s in [5.2, 14.5]); every slab ok, 0 failed boxes; 282-368 boxes/slab;
  local radius r=0.005 passed in every slab; smallest certified box lower bound 1.79e-5 (slab [6.5,6.6]).
- => Theorem A holds on s in [5.2, 14.5]. Numerically the first counterexample appears at s~14.85-14.9.
## R3 replay launched with independent parameters (replay.py): LAM0=44, Q0=90, grid 0.05 from y0=0.80,
   slabs 0.125, r=0.004 -> runs/replay_*.jsonl

## R3 replay complete (runs/replay_*.jsonl)
- 38 slabs of 0.125 covering sigma in [2.6,7.25], contiguous, all ok, 17,512 boxes, min certified lower bound
  8.3e-6, local radius 0.004 everywhere (min mu 4.80, max M 1883). Independent cutoffs LAM0=44, Q0=90, grid 0.05.
- Main run totals: 47 slabs, 14,275 boxes, min lower bound 1.79e-5.
- check_output.txt regenerated from scratch (verify_runs, largey, counterex, sanity_12_6, r2_checks): all pass.

## Task package
- HF tree listing for tasks/PC-006139 is public: Lean challenge (Challenge.lean), tests/verifier/check.py.
  File contents return HTTP 401 (gated, no token). The checker is a Lean formal statement; our result is an
  interval-arithmetic computer-assisted proof, not a Lean proof, so the checker was not run.

## Verdict
- Theorem A: Conjecture 1.3 of Bétermin holds for every s in [5.2, 14.5] (interval-certified, replayed).
- Corollary: triangular lattice is the unique free-scale minimizer for all real 5.2 <= b < a <= 14.5 (self-contained),
  and for all real 2 < b < a <= 14.5 using the small-s range stated in arXiv:2104.09795 (ref [2] there, not opened).
- Theorem C: Conjecture 1.3 is false (certified counterexamples s = 14.9 ... 30; A2 a strict local max for s >= 16 at
  the tested values). Partial result for PC-6139: pairs with a > 14.5 (except Bétermin's (k,6)) remain open.

## Referee fixes (2026-12-10, after claude-work/PC-6139/redteam_referee.md)
Referee verdict: (A) Theorem A / Corollary B SOUND; (B) disproof of Conjecture 1.3 SOUND but NOT NOVEL.
1. Novelty / reframing. Opened D. Sun's repository (README, code/results.json; created 2026-11-27 UTC, Zenodo
   10.5281/zenodo.24585656). Sun certifies: Hess F_s(A2) < 0 for s > 15.904 (analytic; s_loc ~ 15.8847 certified),
   Z2 beats A2 for all s >= 16 (analytic; s_Z2 ~ 15.8695), a rhombic witness at s = 15 (-0.005631..., same as ours),
   quotient-criterion failures at (32,6), (44,6), (22,11), (24,12), (17,15) etc.; first crossing 14.888 is numerical
   only. Our only addition on (B): certified witness at s = 14.9, so with Theorem A the first failure lies in
   [14.5, 14.9). README, PROOF.md (Theorem C) and issue_draft.md now present (A) as the result, cite Sun, and claim
   no priority for (B). Our local-max (s = 16..30) and Z2 certificates are marked as cross-checks covered by Sun.
2. PROOF.md: "A2 is the free-scale minimizer iff Q > a/b" -> "if"; stated that only the sufficient direction is used.
3. local.py now expands about exact rho: Ewald data at the dyadic float point p_f, the offset
   delta = sqrt(3)/2 - fl(sqrt(3)/2) = 5.02e-17 enclosed in Arb and carried through D3_{..y} (mean value theorem);
   the local square is rho + [-R,R]^2 with R = r + 1e-14, covering the float square bnb.py skips. New
   local_recheck.py re-ran it for all 85 recorded slabs with each run's cutoffs (main LAM0=38/Q0=60, replay 44/90):
   all pass; min mu 3.110, max M 2023.0, min margin 3mu/M - R = 6.25e-4 (9 s, python-flint 0.6.0 in a scratch venv).
   (A first pass with the main cutoffs on the replay files failed one replay slab, [2.6, 2.725]: mu 0.87 with Q0=60;
   with the replay's own Q0=90 it gives the recorded mu 4.803. Not a defect, a parameter mismatch in the re-check.)
   The B&B boxes themselves do not depend on local.py; they were not re-run. verify_runs.py re-run: unchanged, True/True.
   check_output.txt: local_recheck section appended (other sections not re-run, inputs unchanged).
4. Luo-Wei arXiv:2212.10727 Remark 1.3 (read in the arXiv source: "Our method of proofs can be easily adopted to
   treat the more general Lenard-Jones potential cases ... s1 > s2 > 1") cited in README, PROOF.md, issue_draft.md as a
   remark without proof.
5. Ref [2] of arXiv:2104.09795 = Bétermin, SIAM J. Math. Anal. 48(5):3236-3269 (2016), arXiv:1502.03839; arXiv
   source read. Thm 1.2.B.2: free-scale triangular optimality for a2 r^-x2 - a1 r^-x1 on squared distances
   (|p|-exponents 2x2 > 2x1 > 2) whenever h(x2) <= h(x1), h(t) = pi^-t t Gamma(t); h decreases on [1, 2.6285], so all
   pairs 2 < b < a <= 5.2569 are covered. It is a pairwise result; the statement that Conjecture 1.3 holds for
   2 < s < 5.2569 is made in arXiv:2104.09795 (citing Rmk 6.18, not numbered in the arXiv source) and was not checked.
   Self-contained claim: 5.2 <= b < a <= 14.5; mixed pairs b < 5.2 < a rely on that statement.
6. Trusted base (python-flint 0.6.0 / Arb, acb.integral) named in README and PROOF.md.
Nothing posted. No Codex/GPT used.
