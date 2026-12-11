# PC-90003: partial independent audit of Marshall's heptagon packing proof (Zenodo v1.0.1)

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/537

**Result.** I found no gap in L. Marshall's computer-assisted proof that regular heptagon packings have density at
most delta_DL = 2(-111 + 492u - 356u^2)/97 = 0.892690686... (u = cos(pi/7); Zenodo 10.5281/zenodo.24451168, v1.0.1).
This is a **partial** re-verification, not a full one.

What it adds to the partial verification already posted in issue #96:

- **The global reduction.** I checked the reduction step by step by hand: saturation, the windowed Delaunay facts,
  the transfer bookkeeping and the angle-count averaging. One step was only asserted, the passage to disc density;
  the report supplies a 4-line proof of it.
- **The interval code.** I audited every discard rule in `rig.py`, `bnb2.py` and `chart_excl.py` for direction and
  rigour. I also checked exactly that every constant enclosure contains its true value.
- **Code against definitions.** I wrote my own interval evaluator of b, f, D5, Chat and Dout from the written
  definitions (mpmath.iv plus exact rationals; no code shared with bnb2). The released code agrees with it at 300
  random points, 86 of them with active transfers.
- **Coverage.** The 99 sweep roots cover the canonical domain. All 116 logs have consistent hashes, targets and
  environment.
- **Random sample.** I drew 5,940 random admissible points spread over all 99 roots and checked every one rigorously
  against the swept inequalities. All pass.
- **Adversarial search.** An adversarial constrained search for violations of (M) and (O) found the double lattice
  as the minimum, and nothing below tau anywhere else.
- **Three new replays.** I replayed three randomly chosen slices from scratch on another machine: main 30 and
  obtuse 27 and 28. Every final counter is identical to the original logs.

The full audit still needs per-box certificates or replays of the remaining roots (report, section 8).

Read `submission/AUDIT-REPORT.md` first.

## Files

- `submission/AUDIT-REPORT.md`: the audit, with file:line references into the release.
- `submission/scripts/`: every script used:
  - `coverage.py`: logs, hashes and root coverage;
  - `check_rig_consts.py`: exact check of the constant enclosures;
  - `hept_check.py`: the independent interval evaluator;
  - `crosscheck_code.py`: released code against the written definitions;
  - `search.py`: random sample and random descent;
  - `search2.py` and `run_search2_all.py`: SLSQP adversarial search;
  - `replay_driver.py`: from-scratch slice replays;
  - `make_check_output.py`: builds `check_output.txt`, including the replay-against-original comparison;
  - `package.py`: builds this folder, replaces local paths and writes `SHA256SUMS`.
- `submission/results/`: the outputs of these scripts. Local paths are replaced by `<WORK>`.
- `check_output.txt`: the summary lines of every check. There is no checking program for PC-90003 (verification: expert).
- `log.md`: the work log.
- `issue_draft.md`: the draft solution issue (not posted).
- `SHA256SUMS`: hashes of every file in this folder.

## Reproduce

Requirements: Python 3.13, numpy 2.5.4, mpmath 1.4.1, scipy, python-flint 0.9.0.

1. Download `heptagon-packing-v1.0.1.zip` from Zenodo record 24451168 and check its sha256 (`53c19877...`).
2. Extract it into an empty folder `REL`. Run everything from another folder:

```
python -I scripts/coverage.py REL                                      # -> results/coverage_out.txt
python -I scripts/check_rig_consts.py REL/src                          # -> results/rig_consts.txt
python -I scripts/crosscheck_code.py scripts REL 150 7                 # -> results/crosscheck_code.txt
python -I scripts/search.py scripts REL out.json 90003 60 2000 1200    # random sample + descent
python -I scripts/search2.py scripts REL main.json 90003 main 2000 out.json
python -I scripts/search2.py scripts REL obt.json 90004 obt 400 out.json
python -I scripts/replay_driver.py REL OUTDIR main:30 obt:27 obt:28    # hours each
```

`crosscheck_code.py` and `replay_driver.py` import or run the released `src/bnb2.py`. Read it first; it does not
use the network and writes only its log and checkpoint.
