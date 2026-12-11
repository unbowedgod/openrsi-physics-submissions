# PC-1199: certified spectral gaps of the self-dual kicked Ising dual transfer matrix for t <= 10 (partial result)

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/599

**Result.** This is a computer-assisted, rigorous check of the gap Delta(t; sigma, hbar) at finite t. All lower
bounds are positive.

1. **Points.** Certified intervals at 60 points (sigma, hbar) for each t = 1..8 (480 in all), and at 5 points for t = 9.
   The sigma range is 0.05..3 and the hbar range 0..1.2. Widths are at most 1e-4, usually about 1e-9.
2. **Half-lines.** For every t <= 10, one certificate holds for **all sigma >= 4 and all real hbar**. For t <= 8,
   one also holds for all sigma >= 3. For example, for every sigma >= 4 and every hbar:
   - Delta(8) is in [0.058750, 0.058759];
   - Delta(10) is in [0.073219, 0.073231];
   - min_{t <= 10} Delta >= 0.058750.
3. **Unimodular counts.** The numbers of eigenvalues +1 and -1 (BKP Table I) are certified for t <= 10. This makes
   lim_{L->inf} K_bar(t, L) rigorous for the even t <= 10: 2, 7, 13 + 2(-1)^L, 18 and 22 + 2(-1)^L at t = 2, 4, 6,
   8, 10.

This does **not** settle the uniform-in-t conjecture: it is finite-t evidence only.

The data show a strong even-odd effect. t = 8 and t = 10 have gaps 3-5 times smaller than t = 7 and t = 9. As
sigma -> infinity the limits are, numerically, 0.0587546 (t = 8) and 0.0732246 (t = 10), against 0.2928932 (t = 7)
and 0.2365918 (t = 9).

**Method.** The matrix is split into left/right dihedral symmetry blocks. Each block is replaced by an exactly
similar symmetrised matrix, which is enclosed in midpoint-radius complex disc arithmetic. Gershgorin discs are then
taken after an approximate eigenvector similarity, with a rigorous correction for the inexact inverse.

The eigenvalues +-1 are pinned by exact integer eigen-operators (BKP Prop. 2) and by Gershgorin's counting theorem.
For sigma >= sigma0, the off-diagonal-magnetisation part is bounded entrywise by exp(-sigma0^2 q^2), uniformly in hbar.

**Checks.**
- An end-to-end model check: E|Tr U^t|^2, computed exactly from the catalog's definition, equals Tr T^L to 4e-15,
  for all four sign choices of (J, b).
- An independent numerical implementation and the full 4^t matrix (t <= 5): every value lies inside its certified
  interval.
- A clean replay: bit-identical results.

Read `submission/REPORT.md` first.

## Files

- `submission/REPORT.md`: statements, method with proofs of the certification steps, what is and is not shown,
  checks, sources and reproduction commands.
- `submission/code/`:
  - `kim_cert.py`: disc arithmetic, blocks, Gershgorin;
  - `exact_ops.py`: exact eigen-operators;
  - `run_point.py` and `run_grid.py`: certified points;
  - `kim_inf.py` and `run_inf.py`: sigma >= sigma0 certificates;
  - `check_full.py` and `num_gap.py`: independent constructions, not rigorous;
  - `r2_compare.py` and `r2_inf.py`: R2;
  - `check_duality.py`: model check against the original chain;
  - `rank_margin.py`: margin of the one floating-point step;
  - `summarize*.py`: tables;
  - `make_check_output.py`: builds `check_output.txt`;
  - `package.py`: builds this folder.
- `submission/results/`: `tables.md` and `gaps_certified.csv` (points); `strong_disorder.md` and
  `gaps_strong_disorder.csv` (half-lines).
- `submission/data/`: raw outputs, one JSON line per certified point with every block's certificate:
  - `cert_*.jsonl`: production runs;
  - `r2*.jsonl`: R2;
  - `cert_r3_*.jsonl`: replay;
  - task lists and logs.
- `check_output.txt`: the summary of all checks, read from `submission/data`. There is no checking program for this
  partial result: the catalog's checker is a Lean statement of the full conjecture.
- `log.md`: the work log. Its last section records the negative outcome on the companion problem PC-1200.
- `issue_draft.md` and `issue_final.md`: the solution issue text (`issue_final.md` is the text as posted).
- `SHA256SUMS`: hashes of every file in this folder.

## Reproduce

Python 3.11 with numpy, scipy and mpmath. The commands are in `submission/REPORT.md` section 6. To rebuild
`check_output.txt` without recomputing anything:

```
python submission/code/make_check_output.py submission/data > check_output.txt
```

## Sources

- B. Bertini, P. Kos, T. Prosen, PRL 121, 264101 (2018), arXiv:1805.00931 (https://arxiv.org/abs/1805.00931).
- A. Flack, B. Bertini, T. Prosen, PRR 2, 043403 (2020), arXiv:2009.03199 (https://arxiv.org/abs/2009.03199).
- Physics Commons catalog, PC-1199: https://openrsi.foundation/openrsi-physics/data/commons_founding.json
