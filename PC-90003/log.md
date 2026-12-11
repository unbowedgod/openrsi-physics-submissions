# PC-90003 work log (regular heptagon packing; audit of Marshall Zenodo v1.0.1)

Times in ET. Machine budget: 3 cores, 2 GB per job.

## 2026-12-11 ~03:07 ET  claim and sources
- Created work folder (claim).
- join.txt fetched (identical to cached copy of 2026-12-11 00:06).
- Catalog commons_founding.json fetched; PC-90003 entry saved to entry_90003.json.
  verification "expert", type conjecture, status open. Audit is complete if the whole proof is
  verified OR a gap is documented with checkable evidence and the affected configurations identified.
- Tracker (GitHub search API, q=repo:OpenRSI-Foundation/physics-commons+90003): total_count 1,
  issue #96 = the problem proposal itself (DTitovAI, 2026-12-03), not a submission. Also searched
  "heptagon" and "Marshall": no solution or challenge issues for PC-90003. So the scout's "no entries"
  is right for submissions; the only entry is the proposal. Issue #96 body records a PARTIAL
  independent verification by the proposer (slice 38 replay, 39g/39h chart removals, widened windows,
  local tube theorem) and says the global geometric reduction and the other sweep domains remain unreviewed.
- Zenodo record 24451168: v1.0.1, 2026-11-23, creator Marshall, Lee; description says
  "AI-generated under Lee Marshall's direction; not peer reviewed and not formally verified."
  One file heptagon-packing-v1.0.1.zip, 1,884,579 bytes (the "1.9 MB zip" of the scout: confirmed),
  md5 2a887037dac556e1e2943d03929699db (matches Zenodo), sha256 53c19877f8daae7e3cf4a867b8b0af23e81732055a9e5b5c4e61578e9decd45c.
- Downloaded into new empty folder zenodo_dl/, extracted (path-traversal check) into zenodo_x/. Treated as untrusted.

## ~03:15-03:30 ET  proof structure and code audit (reading)
- Read README.md, PROOFS-DRAFT.md (all 801 lines), src/rig.py, src/bnb2.py, src/chart_excl.py, runs/dl_ref.json, runs/D5_bins.json.
- Released code hashes match every log: bnb2.py 9f4fb628..., rig.py 1ad0261b..., chart_excl.py 304d8743...,
  f_w030.npy ced5a7aa..., charts_w030c.json 3237cf54..., D5_nodes 87d669a7..., D5_bins afa2c4ac..., dl_ref 79d8402d...
- scripts/coverage.py over all 116 bnb2 logs (coverage_out.txt): every log has target 1.5326754446782214,
  HEPT_MU [-1.1684855e-12, -1.1684853e-12], HEPT_DUAL2=1, argv f_w030.npy 3 2. All end done/stuck 0/open 0
  except main k38 a1 (open 16658) and a1r resume (open 19980), the two intermediate links of the slice-38 chain
  (closed by the six a1s shards; the chain was replayed from the original root by the proposer of #96).
  Main roots: 54, all with the same other coordinates d [1.8019377358048,4], x [0,2], y [1.2,3.5], t1,t2 [-1e-12, 0.8975979010266552];
  t0 union = [-1e-12, 0.8975979010266552], no gaps (exact rational comparison of the float endpoints).
  Obtuse roots: 45, d [2.548,4], x [0,2], y [0.8,3.5], same orientation ranges, t0 union no gaps.
- Built venv313 (CPython 3.13.14, numpy 2.5.4 = the version in the logs, mpmath 1.4.1, python-flint 0.9.0) with uv.

## 03:31 ET  from-scratch replays started (detached; Start-Process, PIDs in replay/pids.txt)
- Random sample (Python random.Random(90003)) among slices never replayed by Marshall or by the #96 proposer:
  main 30, 26, 13, 31, 18, 9; obtuse 38, 6, 5, 9, 20, 22.
- scripts/replay_driver.py runs src/bnb2.py with python -I from replay/ (separate folder), absolute input paths,
  exact argv and HEPT_* env of the original log, checkpoint/resume vars removed, 1 thread.
- Early rate is ~35 boxes/s per process here vs ~270/s in the cloud logs (shared machine).

## 03:55-04:05 ET  replay plan cut down
- Measured: one 3000-box batch of lb_first = 6.75 s CPU / 15.8 s wall here; replay rate ~35-45 boxes/s per
  process (cloud logs ~270-470/s). My processes share a ~3-core cap. The 12-slice sample (~10M boxes) would need
  ~30+ h, so at 03:58 ET I stopped the three drivers and their bnb2 children by PID
  (58840, 57808, 26696, 27356, 49092, 43788); partial logs kept in replay/aborted/ (no verdict, not used).
- New random draw (random.Random(900031)) among never-replayed slices of <= ~600k boxes:
  main k30 (544,000 boxes in a1) and obtuse k27 (483,383). Started 04:04 ET, detached, checkpoint every 600 s.
  PIDs in replay/pids.txt.

## 04:05-04:45 ET  independent checks
- scripts/check_rig_consts.py (search/rig_consts.txt): exact (400-bit) check that every constant enclosure of
  rig.py/bnb2.py contains the true value: PIO2, PI, PI7 = PI*(1.0/7.0), P7I = PI*(2.0/7.0), U_ = cos(pi/7),
  all 24 sin/cos Taylor coefficients (built from a float factorial table, max rel. error 1.4e-16) and 14 atan
  coefficients. 0 failures. (PI7/P7I use the rounded double 1/7; they contain pi/7 only through the 2^-51 widening.)
- scripts/hept_check.py: my own evaluator of b, f, D5, Chat, Dout written from PROOFS-DRAFT sections 0-1:
  mpmath.iv (113 bits), edge directions as complex numbers (no arctangent), exact rationals for D5.
  At the double-lattice triangle (float coordinates) b = acrit - 3e-16 (the float point overlaps by 8e-16).
- scripts/search.py seed 90003 (search/search_seed90003.json):
  random sample, 60 random admissible points in each of the 99 roots: main 3240 points, obtuse 2700 points,
  all certified admissible and all >= tau (worst margins 0.0733 main k19, 0.126 obtuse k19).
  Random-descent chains (2000 per mode, 1200 steps): jammed at contact boundaries; best main 1.53572
  (rigorous margin 3.05e-3 over tau), best obtuse 1.55507 (margin 0.0224). Too weak as a search (never reached the DL).
- scripts/search2.py (SLSQP with a fixed separating edge per pair, re-chosen in an outer loop; constraints with
  1e-11 slack): smoke test of 6 starts already finds b = 1.53300 at distance 0.09 and b = 1.53335 at distance
  0.32 from the DL (rigorous margins 3.2e-4 and 6.8e-4 over tau). Full run (2000 main + 1000 obtuse starts)
  started 04:51 ET (wrapper PID in pids.txt; an earlier cmd.exe launch at 04:37, PID 54200, failed to start
  anything because of quoting).
- scripts/crosscheck_code.py (search/crosscheck_code.txt): released bnb2.b_A at 300 random admissible points
  (point boxes) vs my evaluator: intervals intersect at every point, midpoints differ <= 8.9e-16.
  bnb2.obtuse_extra vs my exact rational Chat(upper) - Dout(lower): at 86 points with an active transfer the code's
  value is larger by 1.0e-12 to 3.0e-12 (its pad), never smaller. f o R = -f, f o m = f, f o S = -f hold to
  6e-19; b invariant under rigid motion + cyclic relabel and under mirror + relabel to 1.7e-18.

## 04:50-05:25 ET  constants, SLSQP search (main)
- Exact constants (mpmath 200-bit): tau - acrit = +1.528e-16; main root d_lo 1.8019377358048 - 2u = -3.8e-14
  (sliver covered); root orientation top 0.8975979010266552 - 2pi/7 = +1.0e-12; 2.548 < RTH = 2.54832478452706929;
  rb0 - RTH = +2.75e-16; |c|_1 = 0.0608750346 so 4(|c|_1+|mu|) = 0.2435001 < Fmax 0.2436; D5 nodes in [0, 0.2334699],
  rows 0,1 and column c=0 exactly zero.
- search2.py main, 2000 starts (random admissible + the 41 end points of search.py), seed 90003, 1046 s:
  all 2000 end points certified admissible with intervals. Global minimum = the double lattice (73 hits, value
  acrit + 1.1e-11 because of the 1e-11 constraint slack). Distinct local minima found next:
  1.533000 (dist 0.09, 19 hits), 1.533353 (0.32, 142), 1.534196 (0.11, 24), 1.538721 (0.44, 517), ...
  Smallest rigorous margin over tau away from the DL (dist > 0.05): +3.245e-4. No point below tau.

## 05:10-05:40 ET  obtuse SLSQP restarted
- First obtuse SLSQP run (1000 starts) took >30 s per start (the float Dhat evaluated D5 66 times per call):
  stopped at 05:25 ET by PID (wrapper chain 51784, 55016, 63196, 45552). Note: my Stop-Process filter matched
  by command line and also hit the tool's own PowerShell process (72116), which then exited; no other process was touched.
  From now on PIDs are stopped only from an explicit list.
- Float (search-only) Dhat replaced by the exact node-based max (D5 is linear in c on each cell for fixed r),
  vectorised: 3.4 ms per objective call; agrees with a 20,001-point dense max on test values.
  The rigorous Chat/Dout bounds (exact rationals) are unchanged.
- Restarted obtuse SLSQP with 400 starts (seed 90004) at 05:38 ET.

## 06:10 ET  obtuse SLSQP result; third replay
- search2.py obt, 400 starts (random admissible + 40 end points of search.py), seed 90004, 2020 s: all 400 end points
  certified admissible. Minimum of b + Dout - Chat = 1.550188 (95 hits) at the symmetric configuration
  d = 2.64844, x = d/2, y = 1.229564, t0 = t1 = 0.224399 (= pi/14), t2 = 0.673198 (= 3pi/14); rigorous margin over
  tau +0.017512. Next minima 1.55507, 1.55582, 1.5775, 1.5789. No point below tau.
- 06:15 ET: third replay, obtuse k28 (467,367 boxes in a1; drawn with random.Random(900032) from the same pool),
  started on the core freed by the search.

## 06:58-07:15 ET  replay obtuse k27 finished; intermediate checks
- obt k27 replay finished at 06:58 ET (10,425 s wall). Final counters identical to the original a1 log:
  processed 483,383, infeasible 104,203, first 64,134, second 29,491, dual 43,864, split 241,691, stuck 0,
  done true, open 0. Verdict line `done`, no open boxes.
- Progress lines are printed by wall time, so replay and original share only some `processed` counts. Every shared
  count has identical counters: k27 7 of 7, main k30 11 of 11 (up to 445,831 of 543,995), obt k28 5 of 5 (up to
  154,951 of 467,367). make_check_output.py now prints this comparison too.
- Fixed run_search2_all.py and the README: the obtuse SLSQP run that produced search/slsqp_obt.json used 400 starts,
  not the 1000 of the stopped first attempt.

## 07:47 ET  replay main k30 finished
- main k30 replay (started 04:04 ET) finished at 07:47 ET, 13,361 s in bnb2 (41 boxes/s). Final counters identical
  to the original a1 log: processed 543,995, infeasible 99,881, first 40,125, second 45,919, dual 86,073,
  split 271,997, stuck 0, chart 0, done true, open 0. All 13 shared progress counts identical (up to 517,729).
- Its driver and bnb2 processes exited by themselves. Still running: obt k28 (driver 41524 -> 49040 -> 29640 -> 55312),
  253,951 of 467,367 at 07:48 ET; expected around 09:00 ET. Waiting for it.
- #96 re-read for the fraction: it replayed main 6, main 38 from its root (all legs, 22,151,565 nodes), the full roots
  of main 39g (8,430,765) and 39h (9,663,737), and obtuse 31. With main 30 and obtuse 27 here that is 42,187,177 boxes.
- Box totals: the release's 125,567,950 (README.md:28) counts only the work after a resume. Counting the fresh runs
  (rp1 / replay_a1) for the resumed slices and the whole slice-38 chain gives 129,794,197 boxes over the 99 roots.

## 08:37-08:50 ET  replay obtuse k28 finished; packaging
- obt k28 replay (started 06:15 ET) finished at 08:37 ET, 8,535 s in bnb2. Final counters identical to the original
  a1 log: processed 467,367, infeasible 101,398, first 63,208, second 27,145, dual 41,933, split 233,683, stuck 0,
  done true, open 0. All 12 shared progress counts identical (up to 409,791).
- Its four processes (41524, 49040, 29640, 55312) exited by themselves; checked by PID. No process of this task is
  left running.
- Replayed by someone other than the author now: main 6, 30, 38, 39g, 39h; obtuse 27, 28, 31 = 42,654,544 of
  129,794,197 boxes (about 33%). Roots replayed by anyone (including the author's own replays): 17 of 99; the other
  82 are single cloud runs.
- Filled the report, README and issue draft; package.py leak patterns now built at run time (the script itself named
  them before); make_check_output.py and package.py added to the packaged scripts.
- Verdict: PROOF HOLDS as far as checked (no gap found); partial independent re-verification. Package:
  submissions/PC-90003/. Nothing posted.
