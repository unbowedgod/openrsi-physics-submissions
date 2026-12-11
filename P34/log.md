# Problem 34 (central-configurations-n8): work log

Started 2026-12-10 ~23:00 ET. Machine: <host> (shared; budget <= 6 cores, 4 GB).

## Step 0: problem + prior art (read)
- Catalog entry read from cached commons.json (no. 34, id central-configurations-n8, status open).
  Goal: interval-certify every planar CC of 8 equal masses; optional completeness cover.
  Scoring per catalog: 20 known classes -> 20 pts (checker actually returns 30 for L2), completeness 50, 21st class 100.
- Package: HF tree listing is public (tasks/central-configurations-n8/{environment/task/check.py, task.md, tests/check.py, judge.py, ...})
  but every file returns HTTP 401 (gated; no HF token on this machine). Checker NOT obtainable. Worked from public material only.
- gh CLI not authenticated; used the public GitHub REST API (read-only) instead.
- Prior Physics Commons issues for "Problem 34" (read bodies + comments, saved in prior/):
  - #37  20/20 classes certified (checker L2, score 30). REJECTED as already known (Doicu-Zhao-Doicu 2022).
  - #87  four classes with rotation order >=3. REJECTED as known (Henot-Rousseau Thm 4.2, Barrabes-Cors Thm 3; 20 classes already certified publicly, joe975 Math Lab page).
  - #79  sharp radius bound = outer coordinate of collinear CC, 2.4758202767526 (unit masses, lambda=1). Accepted.
  - #94  exactly 8 classes have >=2 reflection axes. Accepted.
  - #157 6 collinear bodies force a reflection; asymmetric 8-body CC has <=5 bodies on any line. Accepted.
  - #168 unique minimum-width noncollinear class (catalogue 19), width ~1.7862827757836821. Accepted.
  - #175 all 18 symmetric classes accounted for; any extra class must be fully asymmetric with
         normalized minimum strip width in (1.8681640625, 3.125). Accepted.
  - Math Lab (joe975.github.io/math-lab/central-configurations-8.html): 20 certified, aligned-square family, global coverage pilot unresolved.
- Consequence: re-certifying the 20 classes is NOT a contribution (explicitly rejected twice).
  Only new exclusion results on the asymmetric part (or a 21st class) would count.

## Step 1 (R1): numerical census, n = 5..8  (code/search.py, code/analyze.py)
- Batched Gauss-Newton (pinv steps) on F_i = sum_j (q_j-q_i)/r_ij^3 + (q_i - c) = 0 (m=1, lambda=1),
  random starts uniform in disk radius 1.8; dedupe by sorted mutual distances (tol 1e-7).
- n=5: 4000 starts -> 5 classes; n=6: 6000 -> 9; n=7: 10000 -> 14 (all match Moczurad-Zgliczynski 2019 Thm 1).
- n=8: `python search.py 8 100000 4` -> 99997 converged, 20 classes (467 s). Matches Ferrario / Doicu-Zhao-Doicu count 20.
  Classes sorted by max mutual distance; I = moment of inertia about c (= U for lambda=1):
  0 I=19.8567526 collinear (axes 2) | 1 18.1495907 (1 axis, min width 1.786283 = #168 catalogue 19)
  2 16.8384859 (2 axes, 6 collinear) | 3 16.9824687 (1 axis, width 1.867077 = #175 catalogue 17)
  6 16.1746661 (D4, 4 collinear) | 7 16.4425217 ASYMMETRIC (width 2.6796) | 10 15.7409380 (D4)
  12 15.6182225 (2 axes, 4 collinear) | 13 15.8631741 ASYMMETRIC (width 2.8249) | 16 15.6089177 (2 axes)
  18 15.5307257 heptagon+centre | 19 15.9110210 regular octagon; the rest have exactly 1 axis.
  Widths agree with #168/#175 (same normalisation): their thin-range bound 1.8681640625 sits just above class 3.
- Collinearity census (code/analyze.py, near5.py): max bodies on a line = 8 (class 0), 6 (class 2), 4 (classes 6, 12), else 2.
  NO known class has a line with exactly 5 bodies. Nearest approaches: class 5 (5th body 0.057 off a line), class 1 (0.077).

## Decision point
- Re-certifying the 20 classes = duplicate of #37 (rejected as known). Full completeness for n=8 is far out of reach:
  MZ Table 4 reports 8.49e6 CPU-s for n=7 (x~200 per extra body), i.e. ~1e9 CPU-s extrapolated for n=8.
- Candidate new, crisp result: "no CC of 8 equal masses has a line containing exactly five bodies".
  With #157 (6 on a line + 2 off forces a reflection; 7+1 impossible) this would cut the asymmetric
  line-occupancy bound from <=5 to <=4. #157 explicitly leaves the 8-equal-mass case of 5-on-a-line open.

## Step 2 (R1): rigorous exclusion for "exactly five bodies on a line"
Target theorem T5: no planar CC of 8 equal masses has a line containing exactly 5 bodies.
- Numerical probe (code/explore5.py, 3000 LM starts on the overdetermined 16-eq system with 5 bodies pinned
  to the x-axis): all zero-residual solutions have some off-line v_a = 0 (embeddings of class 0 / class 2);
  best residual with min|v| > 0.02 and min distance > 0.1 is 0.1337 (one repeated local minimum). Clear gap.
- code/bb5.py: interval branch-and-bound in z = (x1..x5, u1..u3, v1..v3), gauge c_x = 0, x ordered, u ordered,
  c_y >= 0, x1+x5 >= 0, radius |q_i - c| <= 2.4758202767527 (imported from #79).
  Tests: contraction by gauge/radius constraints; per-body equation enclosures with exact (monotonicity-based)
  ranges of dx/r^3 over rectangles; cluster-sum equations for colliding groups (MZ 2019 Sec. 4.2);
  I_C = U_C + F_C identity for colliding clusters (MZ 2019 Lemma 12, rederived for c != 0).
  Rounding: every op rounded to nearest then nudged outward by |x|*2^-51 + 1e-300.
  (Bug found and fixed: a subnormal nudge constant 5e-324 made the code 10x slower; nextafter version 3x slower.)
- Checks so far: frange vs 20k random rectangles x 160k samples: 0 violations. Tiny boxes around all 100
  embedded true solutions are never excluded.
- code/embed.py: 100 embeddings of the known solutions with an off body on the line (80 from class 0, 20 from class 2).
- code/krawczyk.py (independent mpmath.iv 80-bit code): Krawczyk K(Z) in int(Z) for all 100, cube radius 3e-4
  (square 11x11 subsystem picked by pivoted QR; cond 20 / 61-65). -> code/kboxes.npy, krawczyk_report.json.
- Throughput ~19k boxes/s/core. Neighbourhood r=0.003 of an embedding: 0.11M (class 0) / 0.74M (class 2) boxes.
- Smoke test (runs/smoketest, 64 chunks, cap 2e5): 42 chunks closed, 22 capped, 0 unresolved.

## Step 3 (R1 result): full exclusion run runs/full1 (finished ~01:00 ET 2026-12-11)
- `python driver.py ../runs/full1 2048 2e7 6` (detached; chunks by contracted bisection -> 2562 chunks covering the domain).
- Result: 2562/2562 chunks closed, 99,322,252 boxes, 49,662,407 leaves, 0 capped, 0 unresolved, 9,475 CPU-s.
  Leaf verdicts: contraction-empty 852,443 | single-body x-eq 18,210,556 | single-body y-eq 16,069,976 |
  cluster-sum x 4,408,485 | cluster-sum y 4,040,821 | cluster identity I_C=U_C+F_C 6,043,998 | inside Krawczyk box 36,128.
  Tree bookkeeping: boxes = 2*internal + roots holds exactly. Max depth 86. Largest chunk 7.5M boxes.
- Krawczyk boxes used by this run (code/kboxes.npy) are each contained in a re-verified box from
  code/krawczyk_sym.py (centre symmetrised so the cube is exactly invariant under the reflection map T_e:
  v -> -v with the two mirror bodies swapped for class 2). All 100: Krawczyk ok, invariant, contains old box
  (K margin >= 8.5e-6). Uniqueness + invariance => the only zero in each box has an off body on the line.

## Step 4 (R2): red-team / independent checks
- Independent leaf audit: code/audit_sample.py re-ran 40 random chunks of runs/full1 with the production tests and
  sampled leaves at rate 0.002 (406 leaves: codes x-eq 168, y-eq 103, I=U 64, cluster-x 36, cluster-y 22, contraction 13).
  code/audit_check.py (separately written: pure Python + mpmath.iv 64-bit, naive enclosures, centre of mass computed
  as the mean without the gauge shortcut, own cluster logic) re-proved 398/406 with budget 2048 sub-boxes (272 s, 6 procs)
  and the remaining 8 with budget 60000 (max 43,003 sub-boxes, 806 s). Total 406/406 confirmed, 0 contradictions.
  (Bug fixed during audit: x*x on intervals containing 0 went negative in mpmath -> used x**2.)
- Constant check: C233_UP = 0.38490017945975064 >= 2/(3 sqrt 3) (margin 2.26 ulp, mpmath 200 bits).
- Gauge / logic review (README "Method"): every CC with a line holding >= 5 bodies maps into the domain (rotation,
  c_x translation, relabelling, two reflections, lambda=1 scaling, #79 radius bound). Read #79's proof (prefix
  majorisation by the collinear equilibrium): no gap found.
- Krawczyk symmetry argument: code/krawczyk_sym.py; each cube exactly T_e-invariant -> unique zero is T_e-fixed ->
  an off body lies on the line, so no exactly-5 solution in any cube.
- Existence (code/exist_embed.py, mpmath.iv + interval forward AD, radius 1e-6 on the reduced subspaces):
  100/100 OK and inside the verified cubes. => Theorem B (only collinear CC and class 2 have >= 5 bodies on a line).
- Literature: one standard web search found nothing settling the five-on-a-line case; #157 states it open.

## Step 5 (R3): clean replay with the verified symmetric cubes
- Hashes of code/data before replay: runs/hashes_before_replay.txt.
- `P34_KBOXES=kboxes_sym.npy python driver.py ../runs/replay_sym 3000 3e7 6` (detached), 4378 chunks.
- R3 result: 4378/4378 chunks closed, 99,321,548 boxes, 49,662,963 leaves, 0 aborted, 0 unresolved, 6,343.6 CPU-s,
  tree bookkeeping consistent; leaf verdict mix matches R1 to within 0.01%. Krawczyk-cube leaves 36,128 (same as R1).
  Full summary: runs/check_output.txt (code/summarize.py).

## Verdict
Theorem A (no line with exactly 5 bodies) and Theorem B (only the collinear CC and class 2 have >= 5 collinear bodies)
proved by computer, conditional on the #79 radius bound; R1 + R3 complete, R2 independent audit 406/406.
Partial result toward completeness (no completeness proof, no new class). Package: submissions/P34.
Not done: official checker (gated), full independent replay of every leaf, trajectory export.

## Step 6 (2026-12-11, 03:20-04:30 ET): referee fix-up
- Adversarial referee report (`referee_report.md`; verdict GAP FOUND, fixable, minor). Finding 1: `fmax` (bb5.py:87)
  and `hpt_hi` (bb5.py:59-65) underflow when a pair-distance bound is below about 1e-150, giving a negative or NaN
  upper bound: `fmax(0,1,1e-200,2e-200)` = -3.85e299 and `frange` an inverted interval (reproduced with the pre-fix code).
- Fix in `code/bb5.py`: `fmax` returns +inf if dn(B0*B0) <= 0; `hpt_hi` returns +inf if s_lo <= 0, den <= 0 or the
  result is not finite; `frange` asserts lo <= hi (a NaN also fails it). Docstring corrected: the outward push is
  |x|*2^-51 + 1e-300, not one ulp with nextafter. Nothing else in bb5.py changed.
- Checks of the fix: the three failing inputs from the referee now give +inf; 200,000 ordinary rectangles give
  bit-identical frange output before and after the fix; 14,355 rectangles with endpoints from 1e-320 to 1 give
  0 violations against 200-bit mpmath (the pre-fix code failed on 11,727 of 14,485 such rectangles in a scratch test); test_bb.py: 0 true solutions excluded and identical
  stats. New `code/test_underflow.py` passes, and fails on the pre-fix bb5.py.
- R3 rerun with the fixed code: `P34_KBOXES=kboxes_sym.npy python driver.py ../runs/replay_fix 3000 3e7 4`, one
  detached process with 4 pool workers, on the same `chunks.npy` as replay_sym (copied; sha256 identical). Hashes of
  the code before the run: `runs/hashes_before_replay_fix.txt` (only bb5.py differs from hashes_before_replay.txt).
- Result: 4378/4378 chunks, 99,321,548 boxes, 49,662,963 leaves, 0 aborted, 0 unresolved, 36,128 Krawczyk-cube leaves.
  All 11 counters identical to the pre-fix replay_sym in every one of the 4,378 chunks, so the guarded branch never
  fired and the same special boxes survive. 522 s of summed per-chunk time, 2.5 min wall (pre-fix replay: 6,344 s;
  the work is identical, so the difference is the machine and its load). `check_output.txt` regenerated by the
  updated `code/summarize.py`: fixed R3 first, the pre-fix R1 and R3 in a labelled section, the verdict last.
- Novelty reframed in README and issue draft: 7 + 1 is Ferrario, SIGMA 13 (2017) 021, Cor. 4.4 (arXiv:1608.00480);
  #157 + #175 give the "six or more on a line" part of Theorem B and the symmetric case of Theorem A; the new part is
  the asymmetric exactly-five case, hence Corollary C. Credits to Ferrario, #157, #175 and #79 (radius bound).
- Wording: the 100 embeddings / cubes are 50 distinct ones, each listed twice (embed.py:46 adds every >= 6-body line
  in both orientations; copies differ by 2.5e-16); confirmed from embeddings.npy and the cube centres.
- Referee line added to README; report copied as `referee_report.md` with a status note. SHA256SUMS regenerated.
