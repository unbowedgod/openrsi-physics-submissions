# P64 · The second Griffiths inequality for O(n) rotors — work log

Started 2026-12-10 (ET). Solver: Claude Code (Claude Opus 5.5). Caps: 2 cores, ~1 GB.

## Intake
- Problem 64 entry read from data/commons.json (frontier-on-rotor-griffiths2): needs a certified strictly negative covariance; all-or-nothing.
- HF package: dataset tree listing is public, but every file under task/, best_run/, runs/, review/ returns "Access ... restricted" (gated, no HF token on this machine). Public README only: checker uses exact rational interval arithmetic (Taylor with rigorous remainder), <= 8 sites, total degree <= 24. Two GPT runs (24 h each) scored 0; side results (unaudited): forests, three sites, rank-one blocks.
- gh issue search: no "Problem 64" solution issue. Founding twin PC-621 has issues #143 (Soga), #259, #371 (partial positive results). Earlier local work of this project on PC-621 lives in work/PC-621 and submissions/PC-621 (cycles/disjoint supports, pair trees, spin-wave and Taylor screens; 600 random Taylor rows, tetrahedron quadrature at 5 couplings, all nonnegative).
- Sources opened (sources/): Herbst arXiv:2209.11850 (zero interaction), Abdesselam arXiv:2207.07603 (Conj. 1.1, CGKS2 coefficientwise), Tomar hexagon:2611.01234v3 (cycles/cacti all N; N=4 theta/outerplanar; N=3 no W4 minor; 3xn grids N=3,4 uniform).

## Round 1 (2026-12-10)

### R1.a Counterexample search (coefficientwise, exact rational)
- r1/moments.py: exact free moments <prod (s_i.s_j)^c> by vertex elimination (pairings / n(n+2)...). Sanity: <(s1.s2)^2>=1/n, triangle 1/n^2, <(s1.s2)^4>=3/(n(n+2)).
- r1/cgks_pair.py: Abdesselam CGKS2 coefficient F(a,b,g)=sum_{al+be=g} binom(g,al)[<a+b+al><be>-<a+al><b+be>] on K4, pair interactions.
  n=3,4: |a|,|b|,|g|<=2: 10584 cases, 0 negative. n=3,5: |a|,|b|,|g|<=3: 292824 cases each, 0 negative (27-30 s).
- r1/cgks_multi.py: one multi-body interaction row v (|v|<=3), gamma=k<=2, |a|,|b|<=2: n=3,4: 58212 cases each, 0 negative.
- r1/realn.py: same at real n in {1/4,...,3}: negatives only for n<1 (n=1/4,1/2,3/4: 402 each); none for 1<=n<=3. Consistent with Abdesselam's belief for N in [1,inf).
- Large-n heuristic (by hand): with J=sqrt(n)K the Gram entries become tilted Gaussians; the 1/n correction to Cov(s01,s23) on K4 is
  (1/n)[2(K02K13+K03K12) - (K02K13+K03K12)] Cov(X^p,X)Cov(Y^q,Y) >= 0 (triangle-pair term beats the negative 4-cycle term of -tr X^4/8n). No sign change.

### R1.b Separator / positive-regression route — fails (certified obstruction)
- Idea: if {u,v} separates e from f, Cov(s_e,s_f)=Cov_t(E[s_e|t],E[s_f|t]), t=s_u.s_v; monotone conditional means would give GKS2.
- r1/pathmono.py (float screen) flagged N=3, path J=(3,6) near t=-1. r1/v5_obstruction.py certifies with interval arithmetic:
  g'(-1)=6R'(3)-R(3) in [-0.0647558979405749546895676713997093028901, -0.0647558979405749546895676713997093028900] < 0 (R Langevin),
  and 2D quadrature reproduces g(t) at t=-1,-0.99,-0.9,0,1 to 15 digits. So conditional bond energies are not monotone in the
  separator's dot product; the route cannot work in general (the covariance itself stays >= 0 in the theorem below).

### R1.c Theorem (theta-type graphs, every N >= 2) — new for odd N >= 5
- Tomar (hexagon:2611.01234v3) Section 4 already has the label/TP2 machinery (Lemma 4.2, 4.3, class K, (K1),(K2)), proves theta graphs for N=4,
  remarks every even N, and leaves N=3 Legendre composition to a companion paper "in preparation". Odd N >= 5 theta graphs: not covered;
  issues #143/#259/#371 cover trees with decorated edges, 2-edge cuts, cacti (checked bodies via gh issue view).
- New lemma: the length-2 path kernel at every N is 0F1(;N/2;(A+Bt)/4), A=J1^2+J2^2, B=2J1J2, = prod_k (1+(A+Bt)/j_{lam,k}^2) (Bessel
  Weierstrass product), zeros t_k=-(j_k^2+A)/B <= -A/B <= -1, so it lies in Tomar's class K for every N. Then Tomar's Lemma 4.2 + (K1),(K2)
  give Cov(s_e,s_f)>=0 on theta graphs whose unmarked branches have length <= 2 (e.g. K_{2,m}, K_{2,m}+uv), every N >= 2.
- r1/v1_twopath.py: closed form = Gegenbauer series to 2.6e-37 (N=3..11), first 5 zeros vanish to 1e-40 and are <= -1.
- r1/v2_tn.py: all minors of order 1-3 of the 8x8 corner of <p_a,K_R p_b> >= 0 for four bundles at N=3,5,7 (consistency of the TN step).
- r1/v3_cov.py: Cov on K_{2,3} (shared vertex and opposite), K_{2,3}+uv, K_{2,4}, theta(1,2,2,2) at N=5,7,9: direct t-integral and
  label formula agree to ~1e-50, all positive. r1/v3b_taylor.py: exact rational Taylor series (orders 8,10,12) for the N=9 weak case
  converges to 1.0918593866791e-4 = v3 value 1.0918593866783e-4.
- Evidence beyond the theorem (numerical only): r1/zeros3.py: path kernels of length 3-4 at N=3,5,8 show only real zeros <= -1.33
  (34-term truncations); r1/tp2mp.py: TP2 of their multiplication matrices. Suggests all theta graphs at odd N (conjecture, not proved).
- r1/v6_longpaths.py (evidence only): minors of order 1-3 of <p_a,K p_b> for path kernels of length 3-4 at N=5,7 all positive (smallest scaled 3x3 minor 2.3e-23 at N=7, J=(1,3,1); 60-digit arithmetic).
- Write-up: proof.md (Lemma 1, Theorem 2, Corollary 3, Proposition 4, screens, evidence, prior work).

## Round 2 (red team) — launched an independent Claude subagent with only proof.md, Tomar's text, DLMF 10.21 and the scripts; asked to re-derive Lemma 1, check that every Tomar result used is stated for general N, check novelty against Tomar's remarks, recompute covariances with its own code, and re-derive Proposition 4. Outputs in r2/.

## Round 3 (clean replay)
- r1/replay.sh run in a fresh scratch copy of r1/*.py: 3 min 48 s, ends "PASS: all assertions held." Output saved as r3_replay_out.txt.
- Official checker: not obtainable (gated HF package, "Access ... restricted" without token).

## Round 2 result (independent Claude red-team agent; scripts in r2/)
- Lemma 1, Theorem 2(2) and Corollary 3: VERIFIED. Independent closed-form vs direct integral (1e-31), zeros at predicted points, 2x2/3x3 minors >= 0 at N=5,7.
- Independent K_{2,3} covariances at N=5,7 by 1D quadrature AND Metropolis Monte Carlo (no kernel formula):
  - shared-terminal pair: 0.0019498 vs MC 0.00194 +- 3e-5;
  - disjoint pair: 0.016445 vs MC 0.01648 +- 3e-5;
  - 15 coupling/pair cases, all positive;
  - matches v3_cov.py to 20 digits.
- Proposition 4: VERIFIED at 30/50/80 digits; g(-1) = 0.6716365 > g(-0.9) = 0.6693014.
- Problems found and FIXED in proof.md:
  - (a) Tomar's Sec. 4 lemmas are stated under "N = 4". Added a paragraph explaining why their proofs are N-independent.
  - (b) Theorem 2(1) is Tomar's Remark 3.1 (not new). Narrowed the novelty claim to 2(2)/(3) and Cor. 3 for odd N >= 5, and wrote out a self-contained proof of 2(1).
  - (c) Theorem 2(3) wording was ambiguous. It is now stated with every path other than P_j of length <= 2.
  - (d) Mentioned that Tomar's Lemma 6.1 (reflection positivity) would give the symmetric subcase.
  - (e) Corollary 3 with zero couplings: added the continuity step.
  - (f) The "covers every graph on <= 4 sites" claim now says "within the stated degree ranges"; n/N wording fixed; noted the v1 URL serves version 3.
- Verdict after R2: result stands as a modest partial result (new special case for odd N >= 5); no counterexample.
