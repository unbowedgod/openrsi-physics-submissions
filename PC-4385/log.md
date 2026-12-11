# PC-4385 work log

Problem: all-order master identity for the mixed (tr(T^2)tr(T^4)) and triple-trace (tr(T^2)^3)
sectors of N=4 Yang-Mills coupled to N=4 supergravity (SO(N)), proving the common exponential form
F^ST = -g^2/(st) e^E, F^DT = -kappa^2/(s(1+b00 s)) e^E found order by order (a_{7,q}, b_{8,q}) in arXiv:2610.12318.

## Step 0: sources and prior work (2026-12-10)
- join.txt read (steps 2-5 followed; step 6 NOT done; nothing posted).
- Catalog entry PC-4385 (live data/commons_founding.json, checked 2026-12-01): status "open", verification "expert".
  Note: the audit note says "partially_resolved"; the live catalog says "open".
  Note: the audit note says 2610.02124 checks the coupled sector through a7/b8; actually that is 2610.12318
  (Chiang, Huang, Weng, "Cornering the Heterotic String"); 2610.02124 (Huang, Wan, Wang, Zhou) is the
  all-order pure SYM / pure SUGRA paper whose collinear method we extend.
- GitHub search API, repo OpenRSI-Foundation/physics-commons, query "4385": total_count 0. No earlier submission.
- No HF package needed (verification "expert", no checker). No HF token available anyway (gated files would 401).
- arXiv TeX sources downloaded to src/a (2610.02124) and src/b (2610.12318, with ancillary .nb).

## Step 1 (R1): derivation plan
Key facts taken from 2610.02124 (sections 2.2-2.4, App. A-C):
- Collinear locus p6=p3, s123=s234=s345=0. Six 3-particle invariants vanish:
  T in {123,234,345,134,135,146}; only 2-particle invariant vanishing is s36.
- After scalar-parity projection PP and discrete R-symmetry, regular remainders drop and each
  vanishing channel T contributes K_T * (product of stripped 4-pt functions), with
  K_T = PP(U_T)/s_T|coll = (eps/2) * (x2+x3, -(x1+x2), -(x2+x3), x1+x3, x1+x2, -(x1+x3)) for
  T = (123,234,345,134,135,146)  [eqs. in App. C.1 and C.2].
- Supersymmetry and the projection act trivially on colour (stated in 2610.12318 sec. 3.1), so the
  same derivation applies to every colour structure c of the SO(N) colour-dressed amplitude:
      sum_T K_T [A4col(T,a) A4col(T^c,a)]_c |coll = 0,
  valid when c has no singular channel at the locus other than these (3 and 6 not adjacent inside one
  trace of length >= 3, and c != tr(36) x ...).
Checks planned: (i) reproduce 2610.02124's planar master equation from colour tr(123456);
(ii) heterotic and IST amplitudes satisfy every mixed/triple equation; (iii) order-by-order solution
reproduces 2610.12318 Sec. 4.1 tables (eq:SUSY_akq, eq:SUSY_bkq) through a7,q and b8,q; (iv) push further; (v) all-order proof.

## Step 2 (R1): master equations for every colour structure (master.py, normal.py)
- master.py builds, for every SO(N) colour structure c, sum_T K_T [A4col(T,a) A4col(T^c,a)]_c on the locus.
  Colour algebra: tr(Xa)tr(aY) = 1/2[tr(XY) - (-1)^|Y| tr(X Y^R)], tr(w) = (-1)^|w| tr(w^R), tr(x)=0.
  4-pt colour-dressed function = 2610.12318 Sec. 2.2 (label eq:single_double_tr) [single_double_tr], F^ST(s,t), F^DT(s,t) conventions (2.8)-(2.9).
- Check (i): colour tr(123456) reproduces the boxed planar master eq. of 2610.02124 (ratio -1/2, constant). PASS.
- Sectors produced: single trace, mixed tr(2)tr(4), triple tr(2)^3 (no tr(3)tr(3): needs graviton exchange, as in 2610.12318).
- "Safe" structures (no s36 gluon pole at the locus): 3,6 not adjacent inside one trace, and no tr(36).
- Check (ii) (check_seed.py): heterotic seed F^ST=-g2/(st), F^DT=-k2/(s(1+b s)) makes EVERY safe equation vanish
  identically (exact sympy); the only nonzero ones are exactly the UNSAFE structures (s36 gluon pole) -> safety
  criterion confirmed. Exponent: for every vanishing channel, sum over left+right invariants of v^n equals
  x1^n+..+x4^n for n=3,5,7,9 (exact) -> e^E factors out channel-independently -> any E = sum c_r (s^{2r+1}+t^{2r+1}+u^{2r+1})
  times the seed solves all safe equations. PASS.
- Normalised variables: S(s,t) = -st F^ST/g2 (S sym, S(s,0)=1), D(s,t) = -s F^DT/k2 (D(s,t)=D(s,-s-t), D(0,t)=1).
  Every mixed equation has all D's with the SAME first argument (so 1/(1+b00 s) drops out).

## Step 3 (R1): linearised kernel (fastkernel.py), rigorous upper bound mod p=2^61-1
- MIX+TRIPLE (41 unique eqs): kernel at degree n = 1 (n odd), 0 (n even), n = 1..40. Equals the family count
  (b00 at n=1; s^n+t^n+u^n in S and D at odd n>=3). out_kernel_mix_triple_40.txt.
- MIX alone: one extra kernel direction for every n>=2. TRIPLE alone: ~n/2 extra. Both sectors needed.
- By triangularity (degree-n part = L_n(new) + poly(lower), L_n fixed), this proves through degree 40 that the
  exponential family is the complete formal solution (S through a_{38,q}, D through b_{39,q}).

## Step 4 (R1): all-order analytic proof (found 2026-12-10)
Mixed master identity, colour tr(23)tr(1465) (x1 -> s, x2 -> a, x3 -> c):
   (M1)  (a+c) D(s,a+c) S(a,c) = a D(s,a) S(c,s+a) + c D(s,c) S(a,s+c)
Triple-trace master identity, colour tr(14)tr(23)tr(56):
   (T1)  (x1+x2) D(x1,x2) D(x3,x1+x2) = x1 D(x3,x1) D(x1+x3,x2) + (x2+x3) D(x1,x2+x3) D(x3,x2) - x3 D(x1,x3) D(x1+x3,x2)
Proof sketch:
 1. M1 is homogeneous in D(s,.) -> holds for T(s,t)=D(s,t)/h(s), h(s)=D(s,0). d/ds at s=0, tau(t)=d_sT(0,t):
    (a d_a + c d_c) log S(a,c) = (a+c)tau(a+c) - a tau(a) - c tau(c). tau is even (D(s,t)=D(s,-s-t) at s=0)
    -> log S = sum_r 4^r bhat_{2r,2r}/(2r+1) (s^{2r+1}+t^{2r+1}+u^{2r+1}) = E. So F^ST = -g2/(st) e^E.
 2. With S cocycle, M1 <=> (a+c)R(s,a+c) = a R(s,a) + c R(s,c), R=T/S -> t R(s,t) additive -> R = R(s,0) = 1.
    So D(s,t) = h(s) e^E.
 3. T1 at x2=0, order x3: s h'(s) = h(h-1), h(0)=1 -> h = 1/(1+bhat00 s). So F^DT = -k2/(s(1+bhat00 s)) e^E.
 Converse: Step 2 check (ii). Hence the family is exactly the solution set, to all orders.

## Step 5 (R2): red team, independent routes
- kt_check.py: recomputed all six K_T = PP(U_T)/s_T from scratch (explicit Grassmann 3-form extraction per flavour
  family, own permutation signs; 2610.02124's closed forms NOT used), on the App. B spinor chart, approaching three
  random rational locus points along random lines. All 18 values equal (eps/2)(x2+x3, -(x1+x2), -(x2+x3), x1+x3,
  x1+x2, -(x1+x3)) exactly. PASS. (First run's eps^2 sanity line had a sign typo in my check; fixed.)
- proof_check.py: each proof step checked with GENERIC truncated series (degree 7) and abstract functions:
  Step0 M1, T1 are the normalised colour equations (ratios g2*k2, -k2^2); Step1 identity residual 0; tau even;
  Step2 residual 0; Step3 specialisation residual 0; O(x3) term = Riccati; 1/(1+bs) solves it. PASS.
- orders.py (rewritten: first symbolic version too slow, 15 min, and crashed on an empty system at n=1):
  exact-rational nonlinear order-by-order solve of all 40 nonzero safe mixed+triple equations, no family ansatz.
  At degrees 1..9 the only undetermined unknowns are bhat_{0,0}, bhat_{2,2}, bhat_{4,4}, bhat_{6,6}, bhat_{8,8}
  (exactly the five seeds of 2610.12318). With random rational seeds (2 trials), all 45 printed coefficients of
  2610.12318 Sec. 4.1 tables (eq:SUSY_akq, eq:SUSY_bkq) (a_{k,q} k<=7, b_{k,q} k<=8) are reproduced exactly. PASS. out_orders_9.txt.
- family_vs_paper.py: symbolic expansion of the exponential family reproduces the same 45 coefficients. PASS.
  (A first sympy-series version was too slow and was stopped; only my own two PIDs were stopped.)
- Analytic lemma for the exponent (replaces the n=3..9 machine check): on the locus each vanishing channel's two
  sub-amplitudes carry invariants {x1,x2,x3,x4} once each plus one pair +-y (e.g. 123|456: x2+x3 and -(x2+x3)),
  so for every odd n the sum of n-th powers is x1^n+...+x4^n in all six channels.
- equations.txt: all 40 nonzero safe mixed/triple equations (raw F form + normalised form), export_eqs.py.

## Step 6 (R3): clean exact replay
- All scripts copied to submissions/PC-4385/submission/code and from there to a fresh scratch directory with a fresh
  venv (Python 3.11.15, sympy 1.14.0 from requirements.txt); run_all.sh runs every check in sequence.
  Output -> check_output.txt.
- Replay result (exit 0): check_seed, kt_check (18/18 match, eps^2 True), proof_check (all residuals 0),
  orders 9 (45/45 coefficients, 2 trials), family_vs_paper (45/45), MIX,TRIPLE kernel = family at n=1..40.
  MIX-only / TRIPLE-only runs show the expected extra kernel (MISMATCH lines are expected).
- Verdict: survives R1-R3. Package assembled; nothing posted (join.txt step 6 not done).

## Step 7 (R5, 2026-12-10): referee gap closed - Lemma 2.4 (colour-by-colour remainder), proved
Referee R4 (redteam_referee.md): GAP FOUND (fixable). The 2610.02124 regular-remainder lemma was transferred to each colour
structure without proof. Missing: (a) the remainder is bounded where 3-4 dependent channels vanish together; (b) the
non-planar subtractions 134/146 are supersymmetric and R-invariant.
- (a) Proved, in a stronger form: the remainder is REGULAR at a generic locus point. In the App. B chart, O_P is a UFD.
  Each s_T has nonzero gradient, so it is a smooth prime germ. The six gradients have rank 5 (dependent, not
  normal-crossing), but every pair is independent, so the s_T are pairwise non-associate. Residue matching (tree-level
  factorization) makes s_T divide M = B_c prod s_T for each T, hence the product divides M. A safe c has no s36
  singularity (locality), and all other invariants and 4-pt arguments are nonzero at P.
- (b) Proved: U_T is a product of four odd linear forms for any triple. Schouten gives the Qbar / hatQbar
  annihilation, and R gives (-1)(-1) = +1. Planarity is not used.
- Also checked: s_T | PP(U_T) exactly, as a chart polynomial, for all six T (K_T regular everywhere, not only along lines).
- lemma_check.py, out_lemma_check.txt: LEMMA CHECKS PASS. The first run had one random locus point at the chart pole
  x5 = -1 (zoo); the script now redraws in that case.
- proof.md: new Sec. 2.4 Lemma; the transfer was removed from the assumption list; the Theorem now says that (M) and (T)
  hold by Sec. 2 + Lemma 2.4. README: lemma paragraph, checks, and novelty note (verified at 2610.12318 Draft3.tex:463,
  953: they combined the single-trace relations of Elvang et al.; our Step 1 uses (M) alone). issue_draft.md: notes
  updated. run_all.sh now runs lemma_check.py.
- Clean replay (fresh venv in scratch, Python 3.11.15, sympy 1.14.0), 2026-12-10 19:54 ET: exit 0. LEMMA CHECKS PASS; kt 18/18; proof_check residuals 0; orders 45/45 (2 trials); family 45/45; MIX,TRIPLE kernel = family n=1..40; equations.txt identical. Output differs from the R3 replay only by the new lemma section. check_output.txt replaced and SHA256SUMS regenerated. Nothing posted.

## Step 8 (R7, 2026-12-11): second referee SOUND; presentation fixes
Referee R6 (referee_report2.md): SOUND. Lemma 2.4 closes the R4 gap. All 40 non-trivial printed coefficients were
re-derived independently, and the heterotic string values match. Fixes applied; no mathematics changed:
- Coefficient count: "45 printed coefficients" is now "40 non-trivial" (20 a_{k,q}, 20 b_{k,q}) in terms of the 5 seeds.
  The scripts' 45 includes the seeds, which match by construction (README, issue_draft.md, proof.md Sec. 4 and 5).
- proof.md Lemma 2.4 (i): says why exact sample points suffice for a generic P (irreducible, rationally parameterised
  locus; non-vanishing at one exact witness point holds on a dense open set). Part (2) identities are proved by (ii);
  its sampled point is only a check. The referee's symbolic re-check of parts (1)-(2) on the whole locus is cited.
- proof.md Lemma 2.4 (i): the unique-factorisation step is credited to arXiv:2610.02124 App. B; the spectrum assumption
  (only the N=4 vector and gravity multiplets are exchanged) is now stated, and echoed in Sec. 5.
- New submission/lemma_check_symbolic.py: the referee's lemma_indep.py and grass_sym.py merged, plus an overall verdict
  line. Run 2026-12-11 04:23 ET (Python 3.11.15, sympy 1.14.0, 61 s, exit 0): SYMBOLIC LEMMA CHECKS PASS. Output
  inserted in check_output.txt before the final "== ALL DONE" and "exit 0" lines. run_all.sh is unchanged.
- referee_report.md and referee_report2.md: copies of both reports (a local scratch path removed, a copy note added).
  README: referee line and file list.
- SHA256SUMS regenerated with LF line endings and checked with sha256sum -c. Nothing posted.
- 2026-12-11 05:25 ET: R6 issue 4 fixed (proof.md Lemma 2.4 proof, first paragraph). The chart is now justified by
  its gauge fixing being nondegenerate at P (<12> = [34] = 1, first components of lambda_3..6 equal 1), so it is a
  local section near P; O_P is regular trivially, as the chart is affine. The rank-2 spinor matrices are no longer
  given as the reason (they serve the Delta_6 step, already stated at the end of (i)). No mathematics changed.
  SHA256SUMS regenerated with LF line endings and checked with sha256sum -c. Nothing posted.
