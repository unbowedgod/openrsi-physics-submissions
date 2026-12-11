# PC-863 work log (Complete facet descriptions of local Bell correlation polytopes)

## 2026-12-10 Pick
- Loaded join.txt, commons.json (own problems), commons_founding.json (1950 Founding problems).
- Shortlisted checker/lean construction & bound problems not in the taken list; counted prior issues
  via GitHub search API (unauthenticated; gh not logged in):
  PC-293 (1 solution issue), PC-860 (2), PC-1816 (1), PC-322 (2), PC-1610 (2), PC-279 (1), PC-283 (4+),
  PC-859 (0 own; 1 related), PC-274 (0), PC-863 (0), PC-261 (0), PC-273 (1).
- Chose PC-863. Reasons: zero prior issues; exact certifiable criterion (a certified complete list of
  facet classes for a scenario where none is known); the statement itself names (2,2,4,4) =
  two parties, two four-outcome settings each, as an example of an open solved-instance target;
  small polytope (256 vertices, dim 48) so an adjacency-decomposition completeness proof might be
  reachable with modest compute. PC-274 (3333) is out of reach: >1.29e8 classes found by sampling.
- Literature (opened via fetch agent):
  * arXiv:2212.03212 Jesus & Zambrini Cruzeiro, PRA 108, 052220 (2023): (2,2,4,4) 34 classes
    (10 non-lifted), 11,665,992 facets, "possibly complete" (no completeness proof). Also
    (3,3,4,2) 159 classes, (4,3,3,2) 80 classes, unproven. (4,4,2,2) 175 classes proven by PANDA.
  * arXiv:2604.22859 Staufenbiel (2026): adjacency sampling recovers exactly 34 for (2,2,4,4),
    "independent indication ... might be complete", not a proof.
  * arXiv:2611.37893 Zambrini Cruzeiro & Gisin (2026): complete (2,5,3,2),(2,6,3,2); nothing on 2244.
- Target: prove completeness of the (2,2,4,4) facet-class list (or find a missing class).

## R1 setup (2026-12-10)
- PANDA (Lörwald & Reinelt, panda-2016-03-07.tar from comopt.ifi.uni-heidelberg.de, CC BY-NC) built in
  WSL Ubuntu (g++; had to comment out find_package(MPI) and pass -DCMAKE_POLICY_VERSION_MINIMUM=3.5).
- src/gen_panda.py writes L(X,Y,A,B) in full probability coords p(ab|xy) with symmetry generators
  (outcome transposition + cycle per setting, setting swap/cycle, party swap). The Equations
  section made PANDA reject the input ("An inner description must be given"), so equations were
  dropped (*_noeq.panda); PANDA finds the affine hull itself.
- Sanity: L(2,2,2,2) -> 2 classes (positivity, CHSH). L(3,3,2,2) -> 3 classes (positivity, CHSH, I3322). Correct.
- Started: panda -t 4 -c l2244_noeq.panda (ulimit -v 2.5 GB), from scratch, no seeded facets.

## R1 findings so far
- PANDA from scratch on 2244 (main run) spends >1 h CPU on the FIRST class: PANDA computes the ridges of each
  facet by plain Fourier-Motzkin on the facet's vertices, without symmetry (src/algorithm_rotation.cpp,
  getRidges -> fourierMotzkinElimination). The positivity facet has 240 of 256 vertices in dim 47, which
  is the bottleneck (and plausibly why 2244 was never certified).
- Own approach (src/adm_run.py): symmetric ADM where each class F is handled by a PANDA SUB-RUN on vert(F)
  with Maps = random elements of Stab(F) (computed exactly by src/canon2244.stabilizer_fast). PANDA then
  returns ridge classes of F up to that subgroup; each ridge rep is rotated (exact rationals) to the
  neighbour facet and canonicalised under the full group of order 2,654,208 (canon2244.canon: min over
  8*24^3 axis-perm/outcome-perm candidates, last axis by sorting slices). Canon tested invariant on random
  tensors; positivity orbit = 64, stabilizer 41472 (correct).
- Verifier sanity: verify_classes.py on L(3,3,2,2) gives 684 facets in 3 classes (36+72+576), matches literature.
- Lifted CHSH facet (tight 128, stab 4096): sub-run 28 s, 21 ridge classes -> 15 neighbour classes.
- Started adm_run.py with tight<=239 (positivity class deferred).

## R1 result for the 33 non-positivity classes (2026-12-10 ET afternoon)
- adm_run.py (limit tight<=239) processed every class except positivity. Discovered exactly 34 classes,
  total 11,665,992 facets (= Jesus & Zambrini Cruzeiro's 34 classes / 11,665,992 facets).
- Every neighbour of every non-positivity class lies in the 34 classes (closure verified for 33/34).
- Remaining gap: neighbours of the positivity facet (240 tight vertices, stabilizer 41472). Killed the
  from-scratch PANDA run (2 h CPU, 776 MB, still stuck in Fourier-Motzkin on the positivity facet).
- A linear-functional (polar upper/lower level set) argument cannot skip whole positivity orbit: with
  G-invariant orbits the orbit average of any functional is 0 (no nonzero invariant direction). So the
  positivity facet's ridges must be computed: recursive symmetric ADM (radm.py).

## Completeness argument without the positivity facet's ridges (2026-12-10 ~16:00 ET)
- Tried recursive symmetric ADM inside the positivity facet F0 (radm.py): recursion goes 6 levels deep
  into low-symmetry faces (|W|=163, stab 8) and the PANDA leaf ran >20 min / 960 MB on one face. Killed.
- Balinski alone is not enough: F0 (dim 47) has 63 positivity-type facets (39 with 224 vertices, 16 with
  225, 8 with 228), more than 46.
- Lemma used instead (polar / visible-facets argument). c = uniform box (relative interior of L).
  For any point y in aff(L), the facets f with s_f(y) < 0 ("visible from y") form a connected subgraph of
  the facet graph (upper level set of the linear functional y on the polar polytope; simplex-path argument).
  If y = N is a no-signalling (NS) point, no positivity facet is visible from N.
  Every non-positivity facet f is visible from some NS vertex: otherwise f is valid on NS, its face on NS
  contains >= 48 affinely independent deterministic points, so it is a facet of NS, hence a positivity
  inequality, hence f is a positivity facet of L.
  So: if (1) every neighbour of every known non-positivity class is known, and (2) every nonlocal NS
  vertex sees at least one known facet, then any unknown facet U is visible from some NS vertex N; the
  visible set of N is connected, contains a known facet and no positivity facet, so some known
  non-positivity facet has an unknown neighbour, contradicting (1). Hence the list is complete.
- (1) is done (adm_run.py, 33 classes). (2): enumerate NS vertices (lrs on ns2244.ine, CG coords,
  64 inequalities, dim 48; cdd gmp run in parallel), reduce by symmetry (ns_canon.py, tested), and for
  each class find a violated facet in the orbit of a known class (ns_check.py, exact recheck).

## R1 complete (2026-12-10 ~17:00 ET)
- ns_adm.py: symmetric adjacency decomposition over the VERTICES of NS(2,2,4,4) (edges = extreme rays of
  the tangent cone, exact cdd-gmp; canonical forms by ns_canon.py). Exactly 4 vertex classes:
  deterministic (60 zeros, 32097 edges), 1/2-boxes (56 zeros, 1536 edges), 1/3-boxes (52 zeros, 169
  edges), 1/4-boxes (48 zeros, 48 edges). Orbit sizes 256 + 10368 + 110592 + 82944 = 204160 vertices.
  (Matches the classification of two-input d-output NS vertices by Barrett et al. 2005, which I have not
  opened; lrs full enumeration is running as an independent cross-check.)
- ns_witness.py: each nonlocal class rep violates a facet in the class "tight 128, orbit 648"
  (exact values -1/2, -1/3, -1/2). Exact affine-combination reconstruction asserted.
- With step (1) (closure of the 33 non-positivity classes) this proves: the 34 classes /
  11,665,992 facets are the COMPLETE facet list of L(2,2,4,4) (modulo correctness of PANDA's ridge
  enumeration for the classes handled by PANDA sub-runs; R2 re-checks with cdd).

## R2 red team (2026-12-10 ~17:00-17:45 ET)
- r2_verify_reps.py (explicit group enumeration, canonical form independent of canon2244): 34 reps are
  facets (exact rank 47), pairwise inequivalent, stabilizers/orbits identical to canon2244, total
  11,665,992 facets. {"dimL": 48, "group_order": 2654208, "classes": 34, "distinct": 34, "all_ok": true}
- r2_closure.py on all 33 non-positivity classes: classes with <=112 tight vertices (26) recomputed by
  exact cdd (gmp) + exact stabilizer orbit reduction (R1 used PANDA for tight>70); classes with 128-160
  tight vertices (7) recomputed by PANDA with a different random generator set (8 instead of 12) and
  --integer-type=safe. All 33: neighbour-class sets identical to R1; 0 unknown neighbours.
  cdd stabilizer-orbit counts equal R1 PANDA ridge-class counts where both exist (e.g. 29, 65, 83).
- cdd-only re-check of the 7 large classes started (r2_closure_cdd.py): class 28 (tight 128):
  2646 ridges, 57 stabilizer orbits (= PANDA's 57), 0 unknown neighbours, 660 s. Others pending.
- lrs full NS vertex enumeration: two lrs processes were accidentally writing the same output file
  (duplicate launch); both killed, output discarded. Not needed: ns_adm.py is exact and its 4 classes
  match Barrett et al. (quant-ph/0404097, Theorem 1, opened via fetch agent).
- Attempted cdd-without-symmetry on the lifted-CHSH facet (128 vertices) inside adm_run_r2: >15 min,
  replaced by the per-class r2_closure_cdd runs.
- Official checker: HF tree for tasks/PC-000863 is public (environment/, tests/verifier/check.py,
  problem.yaml, statement.md, lean/), but every file download returns 401 (gated, no HF token). Not run.

## R3 clean replay (2026-12-11 00:51 ET)
- Command: PowerShell, $env:PANDA='/root/pc863/panda/build/panda'; python -I code/replay.py from the package, replay_work/ deleted first.
- The first attempt failed at idx 26 because Git-Bash rewrote the PANDA path to C:/Program Files/Git/root/... Rerun from PowerShell.
- Verdict (6470 s): {"problem": "PC-863", "scenario": "(X,Y,A,B)=(2,2,4,4)", "facet_classes": 34, "facets": 11665992, "reps_ok": true, "closure": {"classes_checked": 33, "unknown_neighbours": 0, "methods": ["cdd", "panda"]}, "ns_vertex_classes": 4, "ns_nonlocal_classes_with_known_witness": true, "complete": true, "seconds": 6470}
- check_output.txt = header + full replay_run.txt.
- cdd-only cross-check of large classes: idx 28 passed (2646 ridges, 57 orbits = PANDA, 0 unknown, 660 s).
  - The first queues (27 26 29 / 28 30 31 32) were killed at the 30 min background limit. Idx 27 did not finish in that time.
  - Restarted with a 2 h limit: queue b2 = 29 30 31 32, queue a2 = 27 26. Results are appended below when they finish.
- cdd re-check, final: idx 29 passed (3406 ridges, 41 orbits = PANDA, 0 unknown, 2037 s under load).
  - Queues a2 (27, 26) and b2 (30, 31, 32) were stopped at the 2 h maximum background limit without finishing another class, and were not restarted.
  - Net: cdd confirms 28 and 29; classes 26, 27, 30, 31 and 32 rely on PANDA (two runs, different generators, -i safe).
- Package finalised: verdict filled in README and issue_draft; cdd jsons copied to submission/; trace re-exported with a private-term drop filter; SHA256SUMS built.

## R5 referee follow-up edits (2026-12-11 01:50 ET)
- Referee report (`referee_report.md`, a copy of the work folder's `redteam_referee.md` with a short note on paths): verdict SOUND, no gap in the lemma, symmetry handling or orbit counting.
- Since the 21:24 copy of this log: Normaliz 3.11.1 confirmed the closure of all 33 non-positivity classes (exact ridge and orbit counts, 0 unknown neighbours); cdd-only confirmed classes 26 and 27, so cdd now covers 0-29; cdd for 30-32 was stopped after 3.3 h without finishing. Records in `submission/r4_crosscheck.json` and the R4 section of `check_output.txt`.
- `issue_draft.md`: the "other 5 rely on PANDA only" line replaced with that status; the published-list note updated; Normaliz added to the tools.
- `README.md`: "Result" now states the referee's matches (2023 type breakdown 10/7/4/2/10; one-to-one facet match with Staufenbiel's `results/bell_full_probability/2244`); the lemma's two unstated conditions (G-closed list with NS symmetries inside G; complete NS vertex list) added with their checks; slack bound sentence; "Referee" line.
- `canon2244.py` not changed: the affected check (closure) cannot be rerun in under 20 min on 1 core. The bound is stated in the README instead (max slack 4; the R4 reruns assert < 256).
- Correction to the R3 heading above: "2026-12-11 00:51 ET" is UTC; the replay output files are dated about 19:50 ET on 2026-12-10.
- `SHA256SUMS` regenerated.
- 2026-12-11 03:01 ET, review sub-agent: `"same_as_r1": false` (check_output.txt lines 28-60) is benign. code/r2_closure.py line 46 compares the R3 neighbour set with the state file's R1 list, and code/replay.py lines 38-39 build that state from reps_2244.json without R1 lists, so every comparison is against []. Compared with the R1 lists (submission/r4_crosscheck.json; also checked against R1's work/PC-863/src/adm_state.json), all 33 neighbour-class sets and ridge-class counts are identical, 0 unknown. Added: check_output.txt R5 section (lines 120-161, inserted before the repeated verdict, which stays the last line; R3 and R4 output unchanged) and one README sentence under "R3: clean replay". SHA256SUMS regenerated and verified.
