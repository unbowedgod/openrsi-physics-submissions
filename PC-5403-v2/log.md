# PC-5403 log — Ingleton score supremum M

## Setup (R1)
- Problem: improve bounds on M = sup -Ing/H(ABCD). Known: 0.0925000777 <= M <= 19/124 (Chang, arXiv:2610.05168, read main.tex from arXiv e-print).
- Checker scope (catalogue): "Improve the universal upper bound ... using a Shannon and copy-lemma certificate". HF task package is gated (401/"restricted") -> no checker available; working from public statement + Chang paper.
- No GitHub issues for PC-5403 / Ingleton (gh issue list searched "PC-5403", "Ingleton").
- Chang's anc files are not in the arXiv e-print (tarball has only main.tex/main.bbl); rebuilt everything from the paper's definitions (C1-C3 copy equalities, elemental Shannon).

## copylp.py
- LP: one block of a copy program + G-symmetry on the 15 original coords (equivalent to 4 G-image blocks by averaging).
- Reproduced: Shannon only 1/4; D program 'rs=bd:ac;t=c:adr' 1/6; R program 'rs=bd:ac;tu=cd:abs;v=b:acrst' 5/32;
  Chang P 'rs=bd:ac;tu=cd:abs;v=b:acrst;w=b:crstv' 0.153225806 = 19/124 with Chang's optimal point (69/124, 105/124, 193/248...). Matches paper.

## Searches (R1)
- Machine heavily loaded by other agents (~12 s per 11-var LP). Ran 2 processes.
- candA (replace P's last step, 2295 progs; 208 evaluated): best 19/124 (w=b:crstv, w=b:acrtv); others 0.15455, 0.15493, 5/32. Unions of P with these: still 19/124.
- candB (append 5th step x=X:Z to P, Z = O\X minus 1..4 vars; 2550 progs, random order):
  **first hit after ~60 evaluations: P + `x=v:absuw` -> 0.153153153 = 17/111 < 19/124** (confirmed with dual simplex, 452 s).
  All other appended steps so far give exactly 19/124.
- Optimal original coords: hA=hB=41/74, hC=hD=1/2, hAB=94/111, hAC=hAD=hBC=hBD=115/148, rest 1.
  (Same pattern as Chang's point: I(C;D)=I(C;D|A)=I(C;D|B)=0, C,D determine A,B.)
- Matus 2007 families (4-var restrictions, k=1..100, all perms, E any subset; statement from Kaced-Romashchenko arXiv:1207.5742)
  do NOT cut Chang's point (min slack 0.04 at k=1).

## Certificates
- certify.py: HiGHS IPM+crossover basis -> square exact dual solve with python-flint -> full-coordinate certificate (pair equalities pushed back along a spanning forest).
- verify.py: independent stdlib-only verifier (regenerates elemental rows, copy equalities C1/C2/C3 and G-pairs from the copy string; checks identity, nonnegativity, G-averaging cancellation, primal optimality).
- Sanity: Chang's P -> exact certificate nu=-19/124 (575 Shannon rows, 94 copy eqs), verify.py OK in 1 s.
- Exact certificate for P + x=v:absuw: nu = -17/111 (1047 Shannon rows, 121 copy eqs); verify.py OK; primal optimal point verified -> LP optimum exactly 17/111.
- redteam.py (R2): realizes the copy program on random binary 4-variable laws (standard construction), all regenerated copy equalities hold to 1e-14, all Shannon rows >= -2e-14, identity error <= 4e-15 (Chang P and new program).
- Hill climb, round C (step-5 neighbours of x=v:absuw): x=v:abw and x=v:absw -> 0.153061224490 = 15/98; x=v:abstw etc -> 49/320=0.153125.
- Exact certificate for P + x=v:abw: **nu = -15/98** (1234 Shannon rows, 107 copy eqs), verify.py OK, primal optimal.
  15/98 = 0.1530612245; improvement over 19/124 is 1/6076.
- Round D: x=v:Z for all |Z|<=4 (241 programs), 2 processes.
- Round D (x=v:Z, all |Z|<=4, 241 programs): best 15/98 (abw, absw); 17/111 (abdw, abrw); 49/320 for several; x=v:rtu solver failure (nan, irrelevant).
- Round 6 (6th step y=X:Z on top of x=v:abw, 12 vars, ~70 s/LP under load): first 12 candidates all exactly 15/98.
- Round E (all single-step modifications of the 5-step program: one var added/removed from a conditioning set, or the copied var changed; 41 programs): none below 15/98 (several ties).
- Unions of the best program with three tied neighbours: 15/98 (no gain).
- 15/98 is thus a local optimum of this neighbourhood. Wider search spec in NEEDS_BIG_BOX.md.

## R2 (red team)
- verify.py is independent of the LP builder (own row generation from the copy string); it re-verifies Chang's 19/124 (our reconstruction) and 17/111, 15/98.
- redteam.py on certificate_15_98: realizes the 5-step program on 3 random binary laws (2048 joint states): copy equalities hold to 1.9e-14, Shannon rows >= -2.2e-14, identity residual <= 2.2e-14.
- mutate.py: 7 corrupted certificates (stronger/weaker nu, negative multiplier, fake equality h_a=h_c, degenerate I(a;a|b), different program, non-G symmetry pair) all rejected.
- Soundness of symmetry reduction: verify.py checks the symmetry part sums to zero over G, giving an identity on the four G-image blocks (proof.md).
## R3 (clean replay)
- Fresh scratch directory: copied only submission files; verify.py OK for both certificates; certify.py+convert.py regenerated the 15/98 certificate from the program string -> identical JSON content to the shipped one; verify OK.
## PC-5395 (adjacent)
- Its checker scope needs the Boege-Bolt-Studeny supplementary catalogue of extreme rays (333, 419, 612, 874, 1313); not among the listed sources and the HF package is gated -> not attempted.
## Lower bound
- Beating Boston-Nan 0.0925000777 with explicit distributions was not attempted beyond reading (extensive prior numerical searches; no compute budget here).
- Round 6 resumed when load dropped (~60 s per 12-var LP): 112 of 124 targeted 6th steps tested before the budget ran out;
  **y=v:abtw gives 221/1444 = 0.1530470914**, all others exactly 15/98.
- Exact certificate for Q6 = P + x=v:abw + y=v:abtw: **nu = -221/1444** (2374 Shannon rows, 126 copy equalities, 6 symmetry rows); verify.py OK (4 s); primal optimal point verified (67596 elemental rows).
  221/1444 = 221/38^2; improvement over 19/124 is 2/11191; over 15/98 is 1/70756.
- Round F: hill climb on the 6th step (y=v:Z with Z at distance <=2 from abtw, plus y=X:abtw), 47 programs, 2 processes, 40-min budget.
- Round F result: 47/47 tested; none below 221/1444 (8 ties at 221/1444, one 0.153053, rest 15/98). Search stopped (compute budget).
- R2/R3 for 221/1444 (fresh scratch dir): verify OK (4 s); redteam on 3 random binary laws (4096 states): max deviation 4.0e-14;
  mutate.py: 7 corruptions (incl. nu -/+ 1e-6) all rejected; certificate regenerated from the program string is identical.

## Verdict
SUBMISSION READY (local draft): M <= 221/1444 = 0.1530470914 (exact, copy-lemma + Shannon certificate),
improving 19/124 (Chang 2026) by 2/11191. Package: submissions/PC-5403/. Official checker not runnable (gated HF package).

## <host> sweep (2026-12-10, machine "<host>", 8 cores)
- Sanity: hlp.py (IPM, no crossover) gives 0.1532251 for Chang P (19/124) and 0.1530426 for Q6 (221/1444 = 0.1530471).
  Note: IPM without crossover is ~4.5e-6 off on Q6, too coarse to rank 13-var candidates. 12-var LP 110 s here.
- 13-var full LP (Q6 + z=a:bcdv) with hlp IPM, no crossover: 512 s, 306 MB, solver returned no optimum (nan).
  A full 6732-candidate sweep at that rate is ~70 h on 8 cores -> not feasible in budget.
- Row generation (cp.py, dual simplex warm starts): slower than the full LP (adds most rows; 31 s vs 6 s on 8-var P). Dropped.
- **Extension screen (screen.py)**: x12.py computes the exact optimal vertex of the base program (IPM+crossover basis, exact
  rational solve with flint): Q6 vertex has -Ing = 221/1444 exactly (x12.json). For a candidate step, all base coordinates are
  fixed at that vertex and only the new copy columns are free (feasibility LP). FEASIBLE => the vertex extends, so the candidate's
  LP value is still >= 221/1444 (no improvement). INFEASIBLE => candidate cuts the vertex -> full LP / certify.
  Validation on the 5-step base (15/98 vertex, x11.json): y=v:abtw (known improver) INFEASIBLE; y=v:abt and y=a:b (known ties) FEASIBLE.
  Cost per 13-var candidate: ~11 s with HiGHS IPM (simplex ~25 s, PDLP ~36 s), ~300 MB.
- Round G: all 6732 gen6.py candidates (z=X:Z, |X|=1, |Z|<=4), 8 workers (s6_*.tsv), priority order X in v,y,x,w,b,a,...
- Round G finding: x12 (the exact vertex) is a special point of a degenerate optimal face: 45 candidates "cut" it, but
  z=v:ty certified exactly 221/1444 (tie; certify 982 s, flint OOM on the primal step under load). Fix: vert.py gives
  generic optimal vertices of the 12-var LP (optimal face + random objective, seeds 1-3: xv1-3.json). All three extend z=v:ty.
  Screen order now: xv1 (8 workers) -> xv2 -> xv3 (stage2.sh) -> exact certify on survivors.
- Survivors after ~1450 candidates: z=y:abcw, z=y:abdw, z=y:bcwx, z=b:actw.
  * z=y:bcwx: certify nu = -221/1444 (tie).
  * **z=y:abdw: certify nu = -191/1248 = 0.1530448718** (4856 Shannon rows, 134 copy eqs, 6 sym rows);
    convert + verify.py OK (8 s), primal point checked on all 159757 elemental rows -> LP optimum exactly 191/1248.
    redteam.py: 3 random binary laws (8192 states), worst deviation 7.6e-14.
    191/1248 = 191/(2^5*3*13). Improvement: 1/450528 over 221/1444, 7/38688 over 19/124 (Chang).
- Auto-certified survivors (autocert.sh -> autocert.tsv), exact nu from certify.py:
  z=y:abdw -191/1248 | z=y:abcw -191/1248 (c<->d mirror) | z=t:abcv -191/1248 (different step, same value)
  ties at -221/1444: z=v:ty, z=y:bcwx, z=b:actw, z=a:bctw, z=b:cstw, z=t:abcw, z=u:bcvw.
  No 7th step found below 191/1248.
- Coverage when stopped (18:19 ET, budget): 4190 of 6732 candidates screened. By copy source X:
  v 561/561, y 552/561, x 491/561, w 491/561, b 491/561, a 343/561, t/s/r/u/c/d ~210/561 each.
  Remaining 2542 candidates are listed implicitly as cand6.txt minus s6_*.tsv (workers resume where they stopped).
- Not done (budget): 8th step on top of the 191/1248 program (14 vars, ~16k columns, ~330k rows), |X|=2 copy sources,
  reshuffles of steps 5-6, union of the two 191/1248 steps.
- Memory: screen ~300 MB per worker; certify.py on 13 vars ran out of RAM once in the flint primal step when 8 workers were
  running (the dual nu was already printed). With <= 5 workers beside it, certify finished in 4-7 min.

### Verdict (<host> sweep)
IMPROVED: M <= 191/1248 = 0.1530448718 (exact certificate, verify.py OK, primal optimal, redteam OK),
program rs=bd:ac;tu=cd:abs;v=b:acrst;w=b:crstv;x=v:abw;y=v:abtw;z=y:abdw. Package: submissions/PC-5403-v2/.
