TITLE: [Problem 25] Solution: 400-point Tammes code, max cosine 0.98288264234476 (1.49e-7 below the live Cohn-table entry), a local refinement of Borisov's 2026 table code

### Problem

Problem 25 Tammes problem: spread N points on the sphere as far apart as possible (https://openrsi.foundation/openrsi-physics/#task-tammes-spherical-codes)

### Result

For N = 400 we give a code whose largest pairwise cosine is 0.98288264234476042590 (coordinates read as IEEE doubles; reading the JSON decimals exactly gives 0.98288264234476042445), minimal angle 0.18529120749283749 rad. The live entry in Cohn's table (V. Borisov, 2026; fetched 2026-12-10, re-checked unchanged 2026-12-11) is 0.982882791368 (its coordinates give 0.98288279136785066942). Our code lowers the cosine by 1.490e-7 and raises the minimal angle by 8.09e-7 rad. This is a local refinement of Borisov's 2026 code, not a new packing. Against the frozen N = 400 record line (0.982905526758, A. Jay, table of 2026-11-03) the gain is 2.29e-5, but 99.35 % of that comes from Borisov's table code (2.27e-5); our own contribution is the 1.49e-7 over the live table. The other nine instances in the file (N = 72, 85, 100, 110, 130, 150, 161, 218, 250) are Cohn-table codes copied verbatim; in particular the N = 161 and N = 250 beats over the frozen lines are the table's own codes (Cohn 2026, Borisov 2026), not our work. Only N = 400 carries our gain.

### Claim

improvement of the published record

### Checker verdict

Official checker (tests/check.py, gated Hugging Face dataset) not run: no access token, so no official verdict is claimed. The format is that of #241 (checker-passed): a single submission/tammes.json covering all 10 instances (#241's verdict: "10/10 instances checked ... missing: none"), so we keep all ten. Expected automatic verdict: 3 beats (N = 161, 250, 400) and 7 matches against the frozen lines, with a score that does not measure this contribution (Borisov's table code alone is 2.27e-5 below the frozen N = 400 line; our refinement adds 1.49e-7). Our own two independent exact checkers (Fraction arithmetic over the near-maximal pairs with a float prefilter of margin 1e-7; all-pairs mpmath at 50 digits) agree to 1e-40 on all ten instances. A separate referee recomputed all 79,800 pairs exactly without any prefilter and got the same maximum and pair.

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P25

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P25/trace

### Sources used

- H. Cohn, Table of spherical codes, https://spherical-codes.org/ (plain table https://spherical-codes.org/plain; coordinates https://spherical-codes.org/coordinates/3/<N>; archive https://dspace.mit.edu/handle/1721.1/153543). The N = 400 starting code is Vadim Borisov, 2026.
- Problem 25 catalog and task record: https://openrsi.foundation/openrsi-physics/data/commons.json and https://openrsi.foundation/openrsi-physics/data/tasks.json.
- Earlier submission #241 (D. Belenky), https://github.com/OpenRSI-Foundation/physics-commons/issues/241 and https://github.com/radiatus-generis/physics-commons-problem-25 (file format; its N = 400 value 0.983003406956667 is far weaker than the live table).
- OpenPhysics-Bench review of the benchmark's own Tammes runs (K. Liang, 2026-12-01), https://github.com/OpenRSI-Foundation/openphysics-bench/tree/main/reviews/tammes-spherical-codes (the bench's best internal run reached about 0.982883 at N = 400, above both Borisov's entry and this code).

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run. Python 3.11, NumPy, SciPy (HiGHS LP, SLSQP, L-BFGS-B), numba, mpmath.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

- Method: sequential-LP polish of the minimal angle (HiGHS) plus monotonic basin hopping on the true maximum cosine, seed 51, 250 iterations from the table code. Deterministic: code/replay.py regenerated the submitted N = 400 coordinates bit-for-bit in about 7 minutes on one core (same machine and library versions; not tested across platforms).
- The search keeps the point order. After removing a global rotation of 8.0e-3 rad, the largest displacement is 8.2e-3 rad, the median 4.6e-4 rad, 28 points move more than 1e-3 rad. Of 790 contacts, 770 are shared with the table code's 787. The table code is not first-order stationary on its 787-pair active set (LP residual 3.3e-7). The new code is first-order stationary to double precision with all 790 multipliers positive; its contact cosines agree to 1.4e-13, so the coordinates are converged to about 1e-13 (an independent SLSQP polish lowers the cosine by a further 6e-14). Four points are rattlers.
- The points are not exactly unit vectors (||x|^2 - 1| <= 4e-16); the cosine is that of the normalised vectors, and such rounding changes it by less than 1e-15, far below the 1.49e-7 margin.
- Negative results: no gain at N = 72-250 (same searches; the other nine table codes are KKT-stationary). Global search from random starts could not compete at this budget.
- The code should be credited as a refinement of Borisov's. Nothing was uploaded to Cohn's table. If reviewers prefer, the submission can be cut to the N = 400 instance alone.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
