# Problem 25 · Tammes N = 400: a better 400-point spherical code (local refinement)

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/535

**Result.** A 400-point code on the unit sphere in R³ whose largest pairwise cosine is

    0.98288264234476042590…   (minimal angle 0.18529120749283749 rad = 10.6164041702° )

(Cosine of the angle between the given vectors, i.e. of their radial projections; coordinates read as IEEE-754 doubles. Reading the JSON decimals exactly gives 0.98288264234476042445…; the points satisfy ||x|² − 1| ≤ 4 × 10⁻¹⁶, and any such rounding moves the cosine by < 10⁻¹⁵, far below the 1.49 × 10⁻⁷ margin.)

The live entry in Henry Cohn's *Table of spherical codes* (Vadim Borisov, 2026, fetched 2026-12-10, re-checked unchanged 2026-12-11) is 0.982882791368. Its coordinates give exactly 0.98288279136785066942… (angle 0.18529039860625046 rad). The new code lowers the cosine by **1.4902 × 10⁻⁷** and raises the minimal angle by **8.09 × 10⁻⁷ rad**. Against the problem's frozen record line for N = 400 (0.982905526758, A. Jay, table of 2026-11-03) the cosine is lower by 2.29 × 10⁻⁵. **Borisov's table code accounts for 2.27 × 10⁻⁵ of that (99.35 %), and this refinement for 1.5 × 10⁻⁷.** Only the 1.49 × 10⁻⁷ against the live table is our contribution.

**Context (benchmark's own run).** OpenPhysics-Bench's own best run reached about 0.982883 at N = 400 (reviewer K. Liang, 2026-12-01: 2.23 × 10⁻⁵ below the 30 November table entry 0.982905336297). Borisov's December entry (0.982882791368) and this code are both below it. https://github.com/OpenRSI-Foundation/openphysics-bench/tree/main/reviews/tammes-spherical-codes

**What it is and what it is not.** This is a *local refinement* of Borisov's code, not a new packing. The search only moves points and never permutes them. After a global rotation of 8.0 × 10⁻³ rad is removed, the largest point displacement is 8.2 × 10⁻³ rad, the median is 4.6 × 10⁻⁴ rad and 28 points move more than 10⁻³ rad. Of the 790 contacts, 770 are shared with the table code's 787. The table code is not first-order stationary on its 787-pair active set: no multipliers balance its contact gradients, and the best LP residual is 3.3 × 10⁻⁷ (its 788th pair is 5.2 × 10⁻⁸ below the maximum; the refinement activates it among 20 new contacts). The new code is first-order stationary to double precision (LP residual 0 at solver tolerance; an independent NNLS gives 5 × 10⁻¹⁶), with all 790 multipliers positive. Its contact cosines agree to 1.4 × 10⁻¹³, so the coordinates are converged to about 10⁻¹³ in cosine. Four points are rattlers.

**The other nine instances** (N = 72, 85, 100, 110, 130, 150, 161, 218, 250) in `submission/tammes.json` are copied verbatim from Cohn's table so the file covers all ten instances. This package claims nothing for them. In particular the N = 161 (Cohn 2026) and N = 250 (Borisov 2026) "beats" over the frozen record lines are the table's own codes, copied verbatim, not our work. **The only instance that carries our own gain is N = 400.** The official checker's expected automatic verdict is 3 beats (N = 161, 250, 400) and 7 matches against the frozen lines, so its score does not measure this contribution; only the 1.49 × 10⁻⁷ against the live table does. The same searches were run on them and found no improvement (see "Negative results"). Their sources: 72 Kottwitz 1991; 85, 100 and 130 Sloane–Hardin–Smith 1994–96; 110 Buddenhagen–Kottwitz 1997; 150 Lai et al. 2023; 161 Cohn 2026; 218 Farland 2026; 250 Borisov 2026. All are as listed in the table.

## Exact values (both checkers, `check_output.txt`)

| N | max cosine of this file (exact, 20 digits) | live table (2026-12-10) | frozen record line | status |
|---:|---|---|---|---|
| 72 | 0.90684928544443993988 | 0.906849285445 | 0.906849285445 | table code |
| 85 | 0.92200402634177031482 | 0.922004026342 | 0.922004026342 | table code |
| 100 | 0.93338512890256899072 | 0.933385128903 | 0.933385128903 | table code |
| 110 | 0.93902629086282471044 | 0.939026290863 | 0.939026290863 | table code |
| 130 | 0.94826630931409099391 | 0.948266309315 | 0.948266309315 | table code |
| 150 | 0.95502089389951013066 | 0.955020893900 | 0.955020893900 | table code |
| 161 | 0.95812715988111140289 | 0.958127159882 | 0.958127174616 | table code |
| 218 | 0.96888199514470257187 | 0.968881995145 | 0.968881995145 | table code |
| 250 | 0.97280086199935865604 | 0.972800862000 | 0.972802667761 | table code |
| **400** | **0.98288264234476042590** | 0.982882791368 | 0.982905526758 | **new, beats live table by 1.49e-7** |

Checkers (`code/check.py`):
- **Exact checker.** It reads the coordinates as exact binary fractions. It computes `dot²/(|x|²|y|²)` in `Fraction` arithmetic for every pair that a float prefilter keeps within 10⁻⁷ of the maximum (a margin far above rounding error; an all-pairs exact computation without the prefilter, run by the referee, gives the same value). The square root is taken in mpmath at 60 digits.
- **mpmath checker.** It covers every pair at 50 digits, with the points normalised in mpmath.

The two checkers agree to 10⁻⁴⁰ on all ten instances.

The official checker (`tests/check.py` in the gated Hugging Face dataset) was **not** run, because no access token was available. No official verdict, milestone or score is claimed.

## Method

1. **Download.** The table codes were downloaded from `https://spherical-codes.org/coordinates/3/<N>`.
2. **SLP polish** (`code/opt.py: slp`) maximises the minimal angle with sequential linear programming. The variables are tangent-plane steps for each point plus a bound `s`. The objective is to minimise `s` subject to the linearised `cos_ij + ∇cos_ij·δ ≤ s` on all pairs within a margin of the maximum, with a box trust region. The LP is solved with HiGHS through `scipy.optimize.linprog`, and a step is kept only if the true maximum cosine drops.
3. **Monotonic basin hopping on the true maximum cosine** (`code/opt.py: run_mbh`). One iteration has three steps:
   - **Kick.** Each kick is one of three kinds:
     - a local Gaussian-windowed kick of 0.01–0.2 × the minimal chord, within 1.2–3 chords of a random point;
     - a global kick of 10⁻³–10⁻² chords;
     - a relocation of one point.
   - **Relax.** The configuration is relaxed on the overlap energy `Σ max(0, D² − |xᵢ−xⱼ|²)²`, with D 10⁻⁶ above the current best (numba with L-BFGS-B).
   - **Polish and accept.** The SLP polish is applied, and the new configuration is accepted only if the maximum cosine decreases.
4. **Reproducible route.** Seed 51, 250 iterations, starting from the table code. This route is deterministic: the original run and two replays gave bit-identical coordinates. A separate chain (seed 31, which had already passed through penalty-energy basin hopping) reached the same optimum, with cosines agreeing to 6 × 10⁻¹⁵.
5. **Red-team checks** (`code/r2.py`):
   - KKT stationarity LP for both codes;
   - contact graphs;
   - alignment against the table code;
   - an independent polish by SciPy SLSQP, a different algorithm. Started from the code plus N(0, 10⁻⁷) and N(0, 10⁻⁶) noise, it returns 0.9828826423446969: the same local optimum: SLSQP lowers the maximum cosine by a further 6 × 10⁻¹⁴, i.e. the submitted coordinates are converged to about 10⁻¹³.

## Negative results (same budget, ≤3 cores)

- **SLP from each of the ten table codes.** It changes nothing.
- **Small random kicks (σ = 10⁻⁵…10⁻³) followed by SLP,** 15 trials for each N other than 400. No gain for any of them.
- **Basin hopping on the true maximum cosine.** No gain at N = 250 (about 530 iterations) or N = 218 (about 600 iterations).
- **Penalty-energy basin hopping at N = 250** (about 2,000 iterations). No accepted move.
- **KKT check of the other nine table codes.** All are first-order stationary (residual 0).
- **Global search.** No global search from random starts could compete at this budget. Issue #241's random-start pipeline reached 0.98300 for N = 400.

## Reproduce

Requires Python 3.11 with numpy 2.4, scipy 1.17 (HiGHS), numba 0.65 and mpmath 1.3. From the package root:

    python -I code/replay.py                 # ~7 min, one core: re-runs the N=400 search, rebuilds and checks everything
    python -I code/replay.py --skip-search   # checkers only
    python -I code/r2.py replay_400.txt inputs/cohn_3_400.txt   # red-team report (after a full replay)

`replay.py` does the following:
- hashes the ten input codes;
- re-runs `opt.py 400 mbh 1e9 51 inputs/cohn_3_400.txt 250 replay_400.txt`;
- confirms that the nine table instances in `submission/tammes.json` are verbatim and that the regenerated N = 400 code equals the submitted one (it did, to 0.0);
- runs both checkers.

Bit-identical regeneration may depend on the library versions. On other versions, expect the same optimum to about 10⁻¹³, or a nearby one.

## Sources (all opened)

- H. Cohn, *Table of spherical codes*, https://spherical-codes.org/ (rows, plain table https://spherical-codes.org/plain and coordinates, fetched 2026-12-10). The data set is archived at https://dspace.mit.edu/handle/1721.1/153543.
- Problem 25 catalog entry, https://openrsi.foundation/openrsi-physics/data/commons.json, and the task record (frozen record line, review notes), https://openrsi.foundation/openrsi-physics/data/tasks.json.
- Earlier submission, issue #241 (D. Belenky), https://github.com/OpenRSI-Foundation/physics-commons/issues/241, and its repository, https://github.com/radiatus-generis/physics-commons-problem-25 (file format `submission/tammes.json`).
- OpenPhysics-Bench review of the benchmark's own Tammes runs (K. Liang, 2026-12-01), https://github.com/OpenRSI-Foundation/openphysics-bench/tree/main/reviews/tammes-spherical-codes (as quoted in the task record `tasks.json`; the number 0.982883 is taken from that record and the referee's reading of it).
