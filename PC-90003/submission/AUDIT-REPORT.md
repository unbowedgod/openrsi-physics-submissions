# PC-90003: independent audit of Marshall's heptagon packing proof (Zenodo v1.0.1)

**Verdict: no gap found. This is a partial independent re-verification, not a full one.**
Every step I checked holds. Most of the interval sweep (82 of the 99 root boxes) still rests on
one cloud run each. That part needs either a per-box certificate or a full replay before the audit
asked for in PC-90003 can be called complete.

## 1. What was audited

- **Object.** L. Marshall, *Regular heptagon packings: the Kuperberg double-lattice density is an upper
  bound*, Zenodo record 24451168, v1.0.1 (23 November 2026), DOI 10.5281/zenodo.24451168.
  The release is one file, `heptagon-packing-v1.0.1.zip`: 1,884,579 bytes, md5
  `2a887037dac556e1e2943d03929699db` (the same as Zenodo's), sha256
  `53c19877f8daae7e3cf4a867b8b0af23e81732055a9e5b5c4e61578e9decd45c`. The record describes it as "AI-generated
  under Lee Marshall's direction; not peer reviewed and not formally verified".
- **Claim.** Let u = cos(pi/7), A = (7/2) sin(2 pi/7) and delta_DL = 2(-111 + 492u - 356u^2)/97 = 0.892690686126508...
  Every packing of congruent regular heptagons has upper density at most delta_DL. Equivalently, with
  acrit = A/(2 delta_DL) = 1.53267544467822121..., the adjusted Delaunay-triangle area b* is at least acrit.
- **Proof structure** (PROOFS-DRAFT.md):
  - L1, saturation;
  - L2, Delaunay facts in a finite triangulation for each window;
  - L3, the transfer table D5 across long edges of obtuse triangles and the charge bound Chat;
  - L4, two interval branch-and-bound sweeps: (M) for nonobtuse triangles, which gives b >= tau off the
    chart set E and b >= acrit on E, and (O) for triangles whose longest edge is at least 2.548, which gives
    b + Dout - Chat >= tau;
  - a tube of 1,530 charts around the double-lattice contact curve (Theorem 6.1);
  - L5, averaging by an angle count.
- **Already verified before this audit** (in issue #96 of OpenRSI-Foundation/physics-commons, by the proposer of PC-90003):
  - the widened chart windows;
  - per-box chart membership for every chart removal in main slices 39g and 39h;
  - an independent local tube theorem;
  - a from-scratch replay of main slice 38 (the whole chain);
  - replays of main 6 and obtuse 31.
  
  The proposer left two things open: "the global geometric reduction and the other main and obtuse sweep domains
  require their own review". This audit takes up those two items.

## 2. The reduction (L1, L2, L3, L5 and Lemmas 0.1-1.2): checked by hand, holds

I re-derived each step of PROOFS-DRAFT.md sections 0-5.

| step | verdict | notes |
|---|---|---|
| Lemma 0.1/0.2 (symmetries of f, edge reversal, mirror) | holds | Uses -pi = pi/7 (mod 2pi/7). Checked numerically with the independent evaluator: f o R + f, f o m - f and f o S + f are all below 6.1e-19 at 60 random edges. |
| Lemma 1.1 (canonical box) | holds | x >= 0 because the angle at c0 is at most pi/2. y >= u^2 = 0.8117 from y = \|c0c2\|\|c1c2\|/(2R). If the triangle is nonobtuse, y >= sqrt2 u = 1.2742. b is invariant under rigid motion with cyclic relabelling, and under mirror with relabelling, to 1.7e-18 (numerical check). |
| Lemma 1.2 (d = 2u sliver) | holds, and is not needed | The main root starts at d = 1.8019377358048, which is 3.8e-14 below 2u (exact check). So the sliver lies inside the sweep. |
| L1, L1' (saturation; centres 2u-separated; every open disc of radius 2 meets C) | holds | |
| Lemma 2.1 (triangles near the window have R < 2, are Delaunay for all of C, and their edges are interior) | holds | Typo at PROOFS-DRAFT.md:368: the disc B(q + 2.5n, 2) lies in W_{L+12.5}, not W_{L+4+4.5}, because q is only known to lie in W_{L+8}. It is still inside W_{L+20}, so nothing changes. |
| Lemma 2.2, Cor. 2.3 (angle condition across an edge) | holds | |
| Lemma 3.1 (an obtuse triangle has a unique long edge longer than RTH = 2u sqrt2) | holds | |
| Lemma 3.2 (Din <= Chat) | holds | The donor's cos gamma lies in [-cos alpha_e, 0). Dhat takes the maximum of D5 over that interval. |
| Lemma 3.3 (b* >= acrit) | holds | If the longest edge is below RTH, the triangle is not obtuse and gets no transfer, so (M) applies. If it is at least RTH, then it is at least 2.548, so (O) applies. Exact checks: 2.548 < RTH; rb0 - RTH = +2.7e-16. |
| Lemma 3.4 (transfers cancel up to boundary edges) | holds | Fmax: 4(\|c\|_1 + \|mu\|) = 0.243500 < 0.2436. Dmax: the largest D5 node is 0.233470 <= 0.2335. |
| L5 (angle count, boundary strip, degree bound) | holds | The degree bound ((4+u)/u)^2 - 1 = 28.6 < 29 is correct. The constants depend only on u, A, Fmax and Dmax, so the bound is uniform in the window centre p. |
| tau - acrit | +1.528e-16 > 0 | exact |

**One step is asserted rather than proved.** The passage to the density in the problem statement (discs of radius R
about the origin) is only asserted, at PROOFS-DRAFT.md:286 ("handled by the same proof with discs"). It follows from
the uniform square-window bound in four lines:

1. Fix s and tile the plane by squares Q of side 2s.
2. The area covered inside B(0, R) is at most the sum of the covered areas of the squares that meet B(0, R).
3. Each such square contributes at most 4s^2 (delta_DL + c/s), by L5 applied with the square's own centre p.
4. At most pi (R + 2 sqrt2 s)^2 / (4s^2) squares meet B(0, R). So the covered fraction of the disc is at most
   (delta_DL + c/s)(1 + 2 sqrt2 s/R)^2.

Let R go to infinity and then s go to infinity: the disc upper density is at most delta_DL.

## 3. The interval code: every discard rule is sound

I read `src/rig.py`, `src/bnb2.py` and `src/chart_excl.py` in full. Their sha256 hashes equal those printed in all
116 run logs (`9f4fb628...`, `1ad0261b...` and `304d8743...` respectively).

- **Outward rounding** (`rig.py:14-19`). dn/up move a result by |a| 2^-51 + 2^-1000. That is at least 2 ulp for
  normal numbers, and the 2^-1000 term covers underflow. +, -, *, sq, inv and sqrt (`rig.py:27-55`) use these
  correctly; inv returns [-inf, inf] when the interval contains 0.
- **sin and cos** (`rig.py:72-112`):
  - interval argument reduction by an enclosure of pi/2;
  - 12-term Taylor polynomials with Lagrange remainders |r|^25/25! and |r|^24/24!;
  - interior extrema of rcos detected with a 1e-12 margin, which can only widen the result.
- **arctan** (`rig.py:117-140`): two half-angle steps, an alternating series with a valid remainder, and pi/2 - atan(1/t) for t > 1.
- **Constants** (exact 400-bit check, `scripts/check_rig_consts.py`, 0 failures). Every enclosure contains its true
  value: pi/2, pi, PI7 = PI*(1.0/7.0) and P7I = PI*(2.0/7.0) at `bnb2.py:25-26` and `chart_excl.py:19`,
  U_ = cos(pi/7) at `bnb2.py:21-23`, all 24 sin/cos coefficients and all 14 atan coefficients. Two of these are
  contained only because of the 2^-51 widening: PI7 and P7I use the rounded double 1/7, and the Taylor coefficients
  come from a float factorial table with relative error up to 1.4e-16. They are sound, but by margin rather than by
  construction.
- **Feasibility pruning** (`bnb2.infeasible`, `bnb2.py:178-193`). Each test discards a box only when the condition
  holds at every point of it:
  - an edge certainly below 2u;
  - c0c2 or c1c2 certainly longer than c0c1;
  - x certainly above d/2;
  - R > 2, through r02 r12 > 16 y^2;
  - the triangle certainly obtuse at c2 (main mode only; (M) is claimed only for nonobtuse triangles);
  - certain overlap.

  The overlap test (`sat_axis_gaps`, `bnb2.py:158-176`) takes an upper bound of the gap along each of the 14 outward
  edge normals. That is enough, because two convex polygons with disjoint interiors are separated by a line through
  an edge of one of them.
- **Lower bounds.**
  - Mean-value form `lb_first` (`bnb2.py:206-212`) and second-order Taylor form `taylor2_lb` (`bnb2.py:214-223`):
    the float centre lies in the box, and the half-widths are outward (`half_w`, `bnb2.py:200-204`). The diagonal
    Hessian terms use min(H_ii, 0) and the off-diagonal terms -\|H_ij\| h_i h_j.
  - Automatic differentiation (`bnb2.py:31-91`): the product rule and the first and second derivatives of inv, sqrt,
    atan, cos and sin are correct.
- **Lagrangian bounds.**
  - `lb_dual` (`bnb2.py:373-395`): when only one separating axis remains possible on the box, every feasible point
    separates along it. So h = n.(v_m - c_own) - u >= 0 for every vertex m, and b >= b - mu h for any mu >= 0.
  - `lb_dual2` (`bnb2.py:493-533`): if vertex m is certified strictly inside the other six half-planes, then h_k < 0
    would put it in the interior of the owner, so h_k >= 0 on feasible points.

  The vertex choice and mu are float heuristics. Soundness does not depend on them.
- **Obtuse correction** (`obtuse_extra`, `bnb2.py:336-351`; `ObtTable4`, `bnb2.py:276-328`):
  - The angles are matched correctly: cos at c0 goes with edge 12, cos at c1 with edge 20, cos at c2 with edge 01.
  - The case that straddles the right angle takes the larger of the two branches.
  - Dhat is maximised over c' in [-ca.hi, 0], and Dout is minimised over the box.

  **Formal caveat:** the bilinear table is evaluated at the rectangle corners in round-to-nearest arithmetic, with an
  ad hoc pad of 1e-12 (`bnb2.py:321, 328`). This is not directed rounding. It is sound by an explicit bound:
  - the nodes are at most 0.2335 and the corner parameters lie in [0, 1];
  - so the corner parameters and values are wrong by at most about 1e-15;
  - this is three orders of magnitude below the pad.

  I also compared directly (section 6). At 86 random points with an active transfer, the code's correction is
  1.0e-12 to 3.0e-12 above my exact rational bound on Chat - Dout, and never below it.
- **Chart discards** (`chart_excl.inside`, `chart_excl.py:60-83`):
  - the canonical-to-chart map uses intervals;
  - the float pre-filters (`near`, `cand`) can only reduce the number of discards;
  - membership requires all five g_k <= eta, rows 1-5 within rho and the flex row within eta, with zero tolerance.

  This is sound given Theorem 6.1. Item 5 of #96 checks it box by box for 39g and 39h, the only slices with chart discards.
- **Driver** (`run`, `bnb2.py:415-467`):
  - Splitting at the float midpoint covers the box.
  - Boxes narrower than 1e-7 are dropped but counted as `stuck`; every final log reports `stuck: 0`.
  - A resumed run depends on its checkpoint file. The six resumed slices were replayed from scratch (rp1), and
    slice 38 by the proposer of #96.
- **Do the code and the written proof agree?** Yes. My evaluator, written from the definitions in PROOFS-DRAFT
  sections 0-1, shares no code with bnb2. It uses mpmath interval arithmetic, takes edge directions as complex numbers
  so that no arctangent is needed, and uses exact rationals for D5. At 300 random admissible points, bnb2.b_A and this
  evaluator give intervals that intersect, and their midpoints differ by at most 8.9e-16 (`results/crosscheck_code.txt`).

## 4. Coverage and logs

`scripts/coverage.py` parses all 116 bnb2 logs of the release (`results/coverage_out.txt`).

- **Settings.** Every log has:
  - target 1.5326754446782214;
  - HEPT_MU [-1.1684855e-12, -1.1684853e-12];
  - HEPT_DUAL2=1;
  - f_w030.npy with DR=3, DF=2;
  - the released code and data hashes.
- **Main sweep.** There are 54 roots, and all have the same other coordinates: d in [1.8019377358048, 4],
  x in [0, 2], y in [1.2, 3.5], t1 and t2 in [-1e-12, 0.8975979010266552]. That upper bound exceeds 2pi/7 by 1.0e-12.
  The t0 intervals cover [-1e-12, 0.8975979010266552] with no gap (exact comparison of the endpoints).
- **Obtuse sweep.** There are 45 roots with d in [2.548, 4] and y in [0.8, 3.5], and the same coverage.
- **Final lines.** Every final line reads `done: true, stuck: 0, open: 0`, except for the two intermediate links of the
  slice-38 chain.

## 5. Replays from scratch

I chose the slices at random among the slices that no one had replayed before and that would finish on this
machine: main 30 and obtuse 27 with `random.Random(900031)`, then obtuse 28 with `random.Random(900032)` once a
core was free. They ran from a separate folder with python -I, CPython 3.13.14 and numpy 2.5.4 (the version in the
logs). On this machine bnb2 runs at about 40-50 boxes per second (the cloud logs show 270-470), so each slice takes
hours.

`scripts/replay_driver.py` reads argv and the HEPT_* environment from the original a1 log and drops only the
checkpoint and resume settings. It then runs the released `src/bnb2.py` unchanged, with its own checkpoint every
600 s. None of the three runs needed a resume: each finished in one part.

| Slice | Boxes | Time here | Shared progress counts | Final counters |
|---|---|---|---|---|
| main 30 | 543,995 | 13,361 s | 13 of 13 identical | identical |
| obtuse 27 | 483,383 | 10,402 s | 7 of 7 identical | identical |
| obtuse 28 | 467,367 | 8,535 s | 12 of 12 identical | identical |

- **Final counters.** The comparison covers processed, infeasible, first, second, dual, split, stuck, chart (main),
  done and open. Each replay ends `done: true, stuck: 0, open: 0`.
- **Progress lines.** bnb2 prints a progress line by wall time, so a replay and the original share only some
  `processed` counts. At every shared count, every counter is identical too.
- **What this shows.** The released code, run again on a different machine and CPU, makes the same number of
  decisions of every kind on these slices, so their logs are what the code produces. It does not check the code
  itself; that is sections 3 and 4.

Details are in `check_output.txt` (section 6) and `results/replay/`.

## 6. Independent point checks and adversarial search

- **Random sample of the certified domain** (`scripts/search.py`, seed 90003). I drew 60 uniformly random admissible
  points in each of the 99 roots: 3,240 main points and 2,700 obtuse points. Every point was certified admissible
  with intervals (separation along an edge normal, R <= 2, nonobtuse where required). At every point the swept
  functional is at least tau. The smallest rigorous margins are +0.0733 (main, root k19) and +0.126 (obtuse, root k19).
- **Adversarial minimisation** (`scripts/search2.py`). SLSQP fixes a separating edge for each pair and reselects it
  in an outer loop, so it can slide along contacts. It also starts from the end points of a random-descent search.
  Every end point is then re-checked with intervals.

  - **Main mode** (b over admissible nonobtuse triangles): 2,000 starts. All 2,000 end points are certified
    admissible.
    - The global minimum is the double-lattice triangle, reached by 73 starts. Its value is acrit + 1.1e-11; the
      excess is the 1e-11 constraint slack.
    - The next distinct local minima are 1.533000 (distance 0.09 from the double lattice), 1.533353 (0.32),
      1.534196 (0.11) and 1.538721 (0.44).
    - Away from the double lattice (distance > 0.05), the smallest rigorous margin over tau is **+3.25e-4**.
  - **Obtuse mode** (b + Dout - Chat over admissible triangles with longest edge >= 2.548): 400 starts. All 400 end
    points are certified admissible.
    - The minimum is 1.550188, reached by 95 starts. It is the symmetric configuration d = 2.64844, x = d/2,
      t0 = t1 = pi/14, t2 = 3pi/14.
    - Its rigorous margin over tau is **+0.0175**.
  - Neither search found any admissible configuration below tau. Values come close to acrit (which is below tau by
    1.5e-16) only at the double lattice. That point lies on the chart set, where the proof claims only b >= acrit.
    This search can find counterexamples but cannot prove anything. Still, it confirms that the only near-equality
    region is the one the chart tube handles. The next local minimum is 3.2e-4 above tau, far above the precision
    of the sweep.

## 7. Issues found (none breaks the proof)

1. Formal rigour: the D5 table bounds in `ObtTable4` are float evaluations plus a 1e-12 pad, not directed rounding
   (`bnb2.py:291-328`). They are sound by the error bound in section 3; a one-line proof of that bound should be added.
2. Formal rigour: PI7, P7I and the Taylor coefficients contain their true values only because of the 2^-51 widening
   (`bnb2.py:25-26`, `chart_excl.py:19`, `rig.py:69-86`). They are verified exactly here; it would be cleaner to build
   them from rational enclosures.
3. A gap in the write-up, not in the mathematics: the passage to disc density is only asserted (PROOFS-DRAFT.md:286).
   The argument is supplied in section 2.
4. Typo: W_{L+4+4.5} should be W_{L+12.5} (PROOFS-DRAFT.md:368). Harmless.
5. Process: the sweeps write no per-box certificate.
   - Replayed by someone other than the author: main 6, 38 (from its root), 39g and 39h, and obtuse 31 (all in #96),
     plus main 30 and obtuse 27 and 28 (here). That is 42,654,544 of 129,794,197 boxes, about 33%.
   - The release counts 125,567,950 boxes (README.md:28) because, for resumed slices, it counts only the work after
     the resume. The larger total counts the fresh runs of those slices and the whole slice-38 chain.
   - The author's own replays, of the same code, cover main 2, 5, 39c, 39f and 39g, and obtuse 7, 13, 26, 30 and 44.
   - The other 82 roots are each a single cloud run of the audited code.

## 8. What would complete the audit

- Replay the remaining roots, or better, have bnb2 emit a per-box certificate (box, rule and the numbers used) and check
  it with an independent checker. At this machine's speed, a full replay would take about 130M / 45 per second,
  roughly 33 CPU-days. A cloud run such as the author's took 69 container-hours.
- Add the error bound for the D5 corner evaluation and rational constant enclosures to the code.
- Add the disc-density argument to PROOFS-DRAFT.

## Sources (all opened for this audit)

- L. Marshall, Zenodo record 24451168 v1.0.1, https://doi.org/10.5281/zenodo.24451168 (zip contents read in full: README,
  PROOFS-DRAFT, src/rig.py, src/bnb2.py, src/chart_excl.py, src/tube_recheck_arb.py, run logs; AUDIT2 skimmed).
- Physics Commons PC-90003 catalog entry, https://openrsi.foundation/openrsi-physics/data/commons_founding.json
- Proposal and prior partial verification: https://github.com/OpenRSI-Foundation/physics-commons/issues/96
