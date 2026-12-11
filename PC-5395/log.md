# PC-5395 work log (Faces of the five-variable Shannon cone with entropic relative interiors)

## 2026-12-10 R0 setup
- Local data/commons_founding.json (678 problems) lacks PC-5395; downloaded live catalogue (1950 problems) to dl/founding.json.
- Catalogue: verification "checker", checker_scope = "Rational finite joint laws realizing the exact relative-interior
  facet patterns of tight extreme rays 333, 419, 612, 874 and 1313 in the Boege–Bolt–Studený supplementary catalogue."
- Issue search `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search "PC-5395"` and "5395": no submission (only unrelated #360).
- HF package tasks/PC-005395 listing is public (check.py, audit_catalogue.py, problem.yaml, records.json, redteam/...),
  but every file download returns HTTP 401 (gated, no HF token on this machine). Official checker NOT obtainable.

## R1 (solve) 2026-12-10
Sources opened: arXiv 2509.12439 (Csirmaz, Exploring the entropic region; Problem 1/2 in Sec 9.5), arXiv 2402.14053v3
(Boege–Bolt–Studený, BBS; Sec 7.6, Sec 8 remarks (2),(3)), BBS supplementary site https://cinet.link/data/selfadhe-lattices
(files linrays5/undecided, st5/to-relation.pl, mathematica/doc-ingleton.nb, mathematica/doc-vectors-all.nb),
arXiv 2512.23316v2 (E.P. Csirmaz & L. Csirmaz, five-variable MEM inequalities), arXiv 2012.04092v3 (Studený, conditional
Ingleton inequalities, Theorem 1 + Lemma 4), arXiv 2204.03971 (Boege, no eleventh CII), 2205.11461, 2602.03363, 2512.02767 (scanned).
- Parsed (vector, catalogue no.) pairs: doc-vectors-all.nb -> 1319 rays (dl/rays_all.json); doc-ingleton.nb -> 154 self-adhesive
  types (dl/rays154_ingleton.json). Targets identical in both. Ordering = cardinality-lex nonempty subsets of {1..5}:
  all 1319 vectors are polymatroids under this ordering (sanity check).
- Targets: 333,419,612,874,1313 are tight (h(N)=h(N\i) all i), tight-set rank 30 => extreme rays. #CI zeros 33,35,35,33,29.
- Among the 154 types, exactly 11 violate a (singleton, optionally 1-conditioned) Ingleton instance:
  277,373,421,590,879,910,918,940,1138,1185,1198. 11 + 5 targets = BBS's 16 undecided; targets = the 5 survivors of
  BBS Remark (3) (consistent with "11 types fail rule (I:2)").
- Single-step copy lemma (polymatroid self-adhesivity at every L, |L|=1..4; LP via HiGHS): all 5 targets FEASIBLE
  (self-adhesive). Controls 1,2,50,100 (not in st^sa) infeasible at several L -> LP sanity OK.
- Csirmaz–Csirmaz MEM inequalities need a 4-element restriction violating Ingleton (their Lemma 9); targets satisfy all
  singleton Ingletons, so those inequalities cannot cut them.
- Compound/conditioned Ingleton scan (each element -> A,B,C,D,cond,dropped): 333,419,612,1313: NO violation at all.
  874: violation -1 at A=x1, B=x4x5, C=x2, D=x3 (and symmetric versions).
- Studený Thm 1 premises on violating labelings: 874 has I(x2;x3)=0 and I(x2;x3|x1)=0 -> [1cI] (Zhang–Yeung 1997
  conditional inequality) forces Ingleton(x2,x3 | x1, x4x5) >= 0 for entropic h, but ray value is -1.
  => ray 874 has NO entropic point (no positive multiple is entropic). Not a statement about almost-entropic
  (Kaced–Romashchenko: [1cI] fails for almost entropic).
  Controls (11 Ingleton violators) also hit by Thm 1 premises - consistent with BBS.
- Numbering cross-check: Studeny's original catalogue page is gone (404; Wayback copy is a binary viewer + data
  files), so BBS notebook numbering (which the problem cites) is used. #CI multiset of linrays5/undecided (16 strings)
  equals that of {11 Ingleton violators} u {333,419,612,874,1313}: [(29,1),(31,4),(32,3),(33,4),(35,2),(36,2)].
- DFZ (arXiv 0910.0284) 24 five-variable linear rank inequalities encoded (code/dfz.py). 138 linear types: 0
  violations (sanity). 333,419,612,1313 violate DFZ (4),(5) by -1; 874 violates (4),(9),(10),(15).
- NEW: double-Markov extension LP (code/dmlp.py). Studeny 2021 Lemma 8: A_|_B|C & A_|_C|B (exact) => exists W
  function of B and of C with A_|_BC|W. For an exact realization all such W coexist -> polymatroid extension must exist.
  Single-W LP infeasible for: 874 [(A,B,C)=(2,1,45),(3,1,45)], 333 [(5,2,34)], 419 [(2,1,45),(3,1,45)],
  612 [(3,1,25),(4,1,25)]; 1313: none (23 instances; also none for any pair or triple of W's).
  Controls: 138 linear types, 8638 instances -> all feasible (no false exclusions). 11 Ingleton violators: all excluded.
  => 333, 419, 612, 874 have no entropic point on their rays (pending exact certificate + red team).
- Exact certificates (code/cert.py -> certs_dm.json): integer Farkas certificates (11 elemental y-terms + 11 equality
  multipliers, all denominators 1), verified by an independent exact rebuild (verify()). 
- R2-style reduction (code/reduce_cert.py -> reduced_certs.json): every certificate collapses to the SAME 5-variable
  conditional inequality (up to relabeling; e = fifth variable):
     [Xa _|_ Xb | XcXd  and  Xa _|_ XcXd | Xb]  =>  I(a;bcd) + I(a;c|e) <= I(a;cde) + I(b;c|e)      (CDM)
  proof: Lemma 8 W (function of b and of cd, a _|_ bcd | W) and
     0 <= I(e;a|W) + I(b;c|eW) + I(c;W|ea) + I(d;a|ecW)   [333 labelling a=5,b=2,c=3,d=4,e=1]
       = h_a - I(a;bcd) + h_eb - h_ea - h_ebc + h_ecd + h_eca - h_ecda.
  Violations (ray units): 333 (a,b,c,d,e)=(5,2,3,4,1): -1; 419 (2,1,4,5,3): -1; 612 (3,1,4? see json): -1; 874 (2,1,5?,4?,3): -1.
- Background: copy-lemma(+forced zeros)+DM search for 1313 (|L|=3,4) and iterated DM (2 W's) for 1313 running.
- 1313 resolved by ITERATED double-Markov (code/run_dm2.py, code/cert_1313.py -> cert_1313.json):
  step 1: X1 _|_ X2 | X3X5 and X1 _|_ X3 | X2X5 (exact zeros of the ray) -> W, function of X2X5 and of X3X5, X1 _|_ X235 | W.
  step 2: premises X4 _|_ X2 | X5W and X4 _|_ X5W | X2 are FORCED: exact certificates (6 and 3 elemental terms):
     I(4;5W|2) = I(4;5|2) + I(4;W|25) = 0 + 0;
     I(4;2|5W) + I(1;2|45W) + I(1;5|W) + I(4;W|15) = h25 - h1245 + (h1 - I(1;235)) + h145 - h15 = 5-7+1+6-5 = 0.
     -> V, function of X2 and of X5W, X4 _|_ X25W | V.
  step 3: exact integer infeasibility certificate (17 elemental terms, 13 equality multipliers, denominators 1);
     reduced: 8 nonnegative terms = h2-h23-h4+h34+h35-h245-h345+h2345 + H(4|V),  H(4|V)=h4-I(4;25)=2  -> total -1.
  => ray 1313 has no entropic point either. ALL FIVE checker targets (333,419,612,874,1313) are NOT entropic.
- Background searches stopped (copy+DM for 1313 had found nothing at L=123,124; superseded).

## R2 (red team) 2026-12-10
- Hand reduction of every certificate (code/reduce_cert.py); general (CDM) identity verified symbolically with free
  entropy symbols (submission/cdm_identity.py -> IDENTITY_OK). (a,b,c,d,e): 333 (5,2,3,4,1) LHS 2 RHS 1;
  419 (2,1,4,5,3) 2/1; 612 (3,1,2,5,4) 2/1; 874 (2,1,5,4,3) 4/3.
- 874 also excluded independently by Studeny Thm 1 [1cI] (ZY97): I(2;3)=I(2;3|1)=0, Ingleton(2,3|1,45) = -1.
- Lemma 8 (with conditioning set D) checked on 300 random exact double-Markov distributions (code/lemma8_test.py): all
  three conclusions hold for the connected-component W.
- Control: one-step DM LP on all 138 linear types: 8638 instances, 0 infeasible. Two-step search on 12 random linear
  types (code/control_dm2_linear.py, seed 5395, first 12 W1 per type): running; 0 infeasible so far (see check_output).
- 11 other undecided (Ingleton-violating) types: each excluded by a single W (exact certificates exported too).
- Fresh-context adversarial review (Claude subagent) launched on logic, verifier, numbering, novelty.

## R3 (clean exact replay) 2026-12-10
- submission/replay.py: standalone, stdlib only, no shared code with search; certificates in index-free
  self-describing JSON (code/export_certs.py). Result: all 5 targets + 11 others certified non-entropic, < 1 s.
  First run caught a verifier lookup bug (CI pair order W/V vs V/W); fixed by symmetric normalisation.
- Mutation tests: changed multiplier, perturbed ray vector, unjustified function_of row, altered premise, truncated
  premise certificate, negative multiplier -> all rejected.
- submission/check_numbering.py vs BBS doc-vectors-all.nb (sha256 59f0b509...78db): all 16 vectors match numbering.
- Official checker: NOT run (HF gated, HTTP 401). Milestone (realizations) shown impossible.
- Fresh-context review (Claude subagent; scratch in review/): no fatal issues. Lemma 8 with overlapping D valid; nested
  W fine; forced-zero logic sound; replay.py rejected 12 adversarial edits; numbering independently confirmed; no paper
  found settling the rays. FIXABLE: ray 874 already follows from Studeny Thm 1 [3cI] (X=2,Y=3,Z=1,U=45: I(2;1|45)=
  I(2;45|1)=0, Ingleton -1); verified src/2012.04092.txt end of Sec 4: "[3cI]-[4cI] hold for limits of entropy
  functions" (citing Kaced-Romashchenko) => 874 is not even almost entropic. README/issue updated: new content =
  333, 419, 612, 1313 (none violates [1cI]-[5cI] with compound/conditioned variables, code/cond_ingleton.py).
  Reviewer's mismatch note: BBS rule (I:2) with M=empty fails for 6 (not 5) of the 11 - not pursued (not our claim).

## Final 2026-12-10
- Two-step control finished: 12 random linear types, 135,111 instances, 0 infeasible.
- Package assembled in claude-submissions/PC-5395 (README, log, check_output.txt, submission/, SHA256SUMS, issue_draft.md).
  Nothing posted publicly. Verdict: negative result, all five scoped rays certified non-entropic
  (333, 419, 612, 1313 new; 874 follows from published [3cI] and is also not almost entropic).
