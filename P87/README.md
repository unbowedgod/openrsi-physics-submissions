# Problem 87 · independent check of tracker issue #482 (spin-2 Haldane gap)

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/482#issuecomment-7626524744

This folder is **not** a solution submission. It supports a confirmation comment on
https://github.com/OpenRSI-Foundation/physics-commons/issues/482 (D. Titov, gap of H_0 = Σ P⁽⁴⁾ ≥ 1609/6150).

We had worked on Problem 87 independently and reached weaker bounds (0.2456 for rings L ≥ 15 by the
Gosset–Mozgunov lift of an unweighted 7-site block, 0.2127 uniformly). #482 supersedes them, so we did not
post them. What remains useful is an independent re-check of #482's key inputs, with code that shares nothing
with #482 or with our earlier package.

## What was checked (`check/indep.py`, `check/bounds.py`)

- **Weighted 7-site block of #482**, c = (10, 14, 16, 16, 14, 10): smallest positive eigenvalue ≥ 4.722518961
  (> 2359/500 used in #482). Method: P⁽⁴⁾ built in exact SymPy (Lagrange interpolation on the S·S spectrum)
  and compared exactly with the closed form; kernel dimension 624 from explicit integer kernel vectors
  (independence by distinct leading monomials and rank mod p); spectrum above the kernel by Sylvester inertia:
  the S^z = 0 sector is split into the four Z₂×Z₂ blocks (spin reversal, site reflection), each block of
  H − gI is factored by LAPACK Bunch–Kaufman, negative pivots are counted exactly, and a rigorous residual
  bound (e ≤ 1.8e-8) turns the count into a certified eigenvalue bound.
- **Lift arithmetic** (Σc·γ − (s₀ − s₁))/s₁ with s₀ = 1104, s₁ = 984, Σc = 80 and γ = 2359/500 gives exactly
  1609/6150.
- **Window counting** (adjacent coefficient exactly s₁, all others ≤ s₁, diagonal s₀): brute-force check for
  every ring length L = 7, …, 29. It holds from L = 7 on, not only for L ≥ 13.
- **Small rings, certified directly** with the same inertia method: L = 3: ≥ 0.785714, L = 4: ≥ 0.285714,
  L = 5: ≥ 0.403337, L = 6: ≥ 0.298690, L = 7: ≥ 0.350317. All exceed 1609/6150 ≈ 0.261626.

Outputs: `check/indep_output.txt`, `check/bounds_output.txt`.
Reproduce: `python indep.py` (about 30 s, NumPy, SciPy, SymPy, mpmath, python-flint), `python bounds.py`.

## Limits

This is a check of #482's numerical inputs and of the counting step, not a new proof. Combining it with
#482's own lift argument gives gap(H_0) ≥ 1609/6150 on every periodic ring L ≥ 3; we did not re-derive the
rest of #482's argument.

## Credit and tools

Danilo Hernandez | Independent researcher | | unbowedgod | reviewer, with AI assistance (Claude Code).
Tools: Claude Code (Claude Opus 5.5) referee agent; Python 3.11 with NumPy, SciPy, SymPy, mpmath, python-flint.
The redacted session export is in `trace/`.
