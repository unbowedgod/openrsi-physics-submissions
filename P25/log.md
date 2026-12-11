# P25 tammes-spherical-codes — work log

Limits for this run: <=3 cores, <=1 GB RAM, kill by PID only, nothing public.

## R0 sources (all opened 2026-12-10)
- Catalog: https://openrsi.foundation/openrsi-physics/data/commons.json (Problem 25) and data/tasks.json.
  N = 72, 85, 100, 110, 130, 150, 161, 218, 250, 400. Frozen record cosines (table of 2026-11-03):
  0.906849285445, 0.922004026342, 0.933385128903, 0.939026290863, 0.948266309315,
  0.955020893900, 0.958127174616, 0.968881995145, 0.972802667761, 0.982905526758.
- Submission format (from issue #241, repo radiatus-generis/physics-commons-problem-25):
  `submission/tammes.json` = {"72": [[x,y,z],...], ...}. Checker `tests/check.py` is in the gated HF
  dataset (not accessible: no HF token). Score: 30/instance for match/beat, log ramp below.
- Prior issues: only #241 (Belenky, L0, score 12.0143, N=72 matched, others below). Nothing beats the table.
- Bench review notes (tasks.json review_changes): the bench's best run beat the FROZEN table at 161, 250, 400;
  by 30 Nov the live table had overtaken 250, matched 161, 400 still beaten then.
- LIVE Cohn table (https://spherical-codes.org/plain, fetched 2026-12-10) — this is the bar now:
  72 0.906849285445 (Kottwitz 1991) | 85 0.922004026342 (SHS) | 100 0.933385128903 (SHS) |
  110 0.939026290863 (Buddenhagen-Kottwitz 1997) | 130 0.948266309315 (SHS) | 150 0.955020893900 (Lai et al. 2023) |
  161 0.958127159882 (Cohn 2026) | 218 0.968881995145 (Farland 2026) | 250 0.972800862000 (Borisov 2026) |
  400 0.982882791368 (Borisov 2026).
  Coordinates downloaded from https://spherical-codes.org/coordinates/3/<N> into dl/cohn/c<N>.txt.

## R1 compute
- check.py (two independent checkers: exact Fraction max cos^2 + mpmath 50-digit all-pairs) reproduces all ten
  table values (table_check.txt); every table code rounds up to the listed 12-digit cosine.
- opt.py: numba overlap-penalty energy + Riesz energy (L-BFGS), and SLP polish (HiGHS LP, tangent steps,
  trust region; maximise t s.t. linearised cos_ij <= cos t over near pairs).
- SLP started exactly at each table code: no change for any N (first-order stationary / LP stuck).
- SLP after a 3e-4 random perturbation: N=400 table code 0.9828827913678508 -> 0.9828827910410939 (better!).
- refine.py (perturb sigma in {1e-5..1e-3} + SLP, keep best), seed 1, 6 trials:
  N=400 -> 0.9828827574366787 (gain 3.39e-8 in cos vs live table 0.982882791368).
  N=250 -> no gain (table code is a strict local optimum; all perturbations return to 0.97280086199936).
- (finished, see below) Running: refine 400 x150 trials seed 2 (runs/refine400_s2.log); refine all other N x15 seed 3 (runs/refine_all_s3.log).
- refine 400 seed 2 (150 trials): best 0.9828827418248618 (gain 4.95e-8).
- refine all other N, 15 trials each (seed 3): NO gain for 72..250 — every other table code is a strict local optimum.
- opt.py rec (penalty-energy MBH at target 1+2e-6 above record, big kicks): N=400 s11 -> 0.982882661044761,
  s12 (from s11 best) -> 0.982882645029138 (gain 1.46e-7); acceptance ~0 after that, killed (PID).
  N=250 rec s21: acc=0 in ~2000 its, nothing; killed.
- opt.py mbh (true max-cos MBH: small local/global kicks -> penalty relax -> SLP, accept if maxcos drops):
  N=400 s31 from 0.982882645029138 -> 0.9828826423447666 so far. Launched mbh 250 s41 and mbh 218 s42 (40 min).
- mbh 250 s41 (~530 its, 250 SLPs) and mbh 218 s42 (~600 its, 310 SLPs): no improvement at all; stopped by PID.
- Exact check of N=400 candidate 400_0.982882642344767_m31: maxcos 0.98288264234476667769,
  angle 0.18529120749280355878 rad vs table 0.18529039860625046486 rad (+8.09e-7 rad).
- Launched two independent mbh 400 chains from the TABLE code (s51, s52, 30 min) to see chain-to-chain spread.
- Stopped all 400 chains by PID once converged: s31 (from s12 best) and s51 (from the TABLE code, independent seed)
  both end at the same optimum 0.98288264234475..6 (agree to 6e-15); s52 stuck at 0.98288274182 (= refine2 optimum).
- opt.py mbh got an iteration cap + output file; replay of s51 for 250 iterations reproduces the original log
  bit-for-bit (same maxcos at k=4,5,7,20,24,26,30,34...). This is the reproducible route used for the package.

## R2 red team (r2.py, runs/r2_400.txt, runs/kkt_table.txt)
- Candidate (s31 best; the submitted s51 code gives 7.96e-3 / 4.6e-4 / 28, see R3) vs Borisov table code: same point order kept by the search; after removing a global
  rotation of 7.5e-3 rad, per-point displacement max 8.2e-3 rad, median 4.5e-4 rad, 27 points moved >1e-3 rad.
  => it is a LOCAL REFINEMENT of Borisov's 2026 code, not a new packing. Contact graph: 790 contacts (table 787),
  770 common, 20 new, 17 lost; 4 rattlers (table 5).
- KKT certificate (LP: lambda>=0, sum 1, || sum lambda grad cos ||_1 min): candidate residual 0 at LP tolerance (stationary to double precision,
  790 positive multipliers); Borisov table code residual 3.3e-7 -> NOT first-order stationary, which is why it could
  be improved. All other nine table codes: residual 0 (stationary) -> consistent with no refinement found there.
- Independent polish with SciPy SLSQP (different algorithm) from candidate + N(0,1e-7) and N(0,1e-6):
  0.9828826423446970 — same local optimum to 6e-14.
- Earlier "no one-to-one match" alignment line was an ICP bug (random-init trimmed ICP locked onto lattice shifts);
  replaced by Kabsch on identity matching, which is valid because the search never permutes points.

## R3 clean replay (submissions/P25, check_output.txt)
- Package: inputs/ = the ten table codes (verbatim downloads), code/ = check.py, opt.py (table path -> inputs/),
  r2.py, refine.py, replay.py; submission/tammes.json = nine table codes verbatim + N=400 code from the seed-51 route.
- `python -I code/replay.py` re-ran the seed-51 search from inputs/cohn_3_400.txt (250 its, ~6.5 min, 1 core):
  regenerated N=400 code equals the submitted one (max |diff| 0.0) — third bit-identical run of that route.
  Both checkers on submission/tammes.json: N=400 maxcos 0.9828826423447604259, angle 0.185291207492837493 rad;
  live table 0.982882791368 -> cos lower by 1.490e-7, angle higher by 8.09e-7 rad; frozen line lower by 2.288e-5.
  Other nine: table values (match within 12-digit rounding).
- r2.py on the replayed code: KKT residual 0 (790 multipliers > 0), table code 3.3e-7; SLSQP same optimum to 6e-14.
- Official checker NOT run (gated HF dataset, no token).

## Verdict
SUBMISSION READY (N=400 only): improvement of the live Cohn-table entry for N=400 by local refinement of
Borisov's 2026 code; no improvement for the other nine N.
