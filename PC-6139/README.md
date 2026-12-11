# PC-6139: triangular optimality for all real planar exponent pairs 5.2 ≤ b < a ≤ 14.5 (partial result)

**Main result.** For unit-area planar lattices, Bétermin's function F_s(L) = −Σ'(s log|p| + 1)|p|^{-s}
(Conjecture 1.3 of arXiv:2104.09795) is uniquely minimized by the triangular lattice A₂ for **every s ∈ [5.2, 14.5]**.
This is a rigorous, interval-arithmetic computer-assisted proof, run twice with independent discretisation parameters.
By Bétermin's monotonicity argument (arXiv:2104.09795 §3.1, §3.3), it follows that for **all real exponents
5.2 ≤ b < a ≤ 14.5** the triangular lattice is the unique free-scale (determinant free) minimizer of
c₁ζ_L(a) − c₂ζ_L(b) (any c₁, c₂ > 0), hence of the PC-6139 energy ζ₂(S,a)/a − ζ₂(S,b)/b. This range is
self-contained. Pairs with both exponents in (2, 5.2569] are covered directly by Bétermin 2016 (SIAM J. Math. Anal.
48, Thm 1.2.B.2, arXiv:1502.03839). The mixed pairs b < 5.2 < a ≤ 14.5 also follow, but only by granting
arXiv:2104.09795's statement that Conjecture 1.3 holds for 2 < s < 5.2569 (deduced there from the 2016 paper; we
did not check that deduction). Luo–Wei (arXiv:2212.10727, Remark 1.3) remark that their method "can be easily
adopted" to general exponents; no proof for general pairs is given there.

**Conjecture 1.3 fails above ≈ 14.9: an independent confirmation of D. Sun's disproof, not a new result.** Dajun Sun
disproved Conjecture 1.3 first (https://github.com/moyu474/betermin-conjecture-disproof, Zenodo DOI
10.5281/zenodo.24585656, 2026-11-27): analytically for s ≥ 16 (via Z²) and s > 15.904 (A₂ a local maximum), with a
certified witness at s = 15 and a numerical first crossing at s ≈ 14.888. Our independent certificates agree where
they overlap. They add one thing: a certified counterexample at s = 14.9, which together with the main result
brackets the first failure point in [14.5, 14.9). So the monotonicity route stops below s = 14.9; larger exponents
need the pairwise criterion, which Sun shows fails for some pairs with a ≥ 16.

**Not claimed:** pairs with a > 14.5 (apart from the previously published (12,6) and (k,6), k ≤ 24, in
arXiv:2104.09795), dimensions ≥ 3, and any priority for the disproof of Conjecture 1.3.

## Method (details in submission/PROOF.md)
- Shape z in the fundamental domain; Φ(z,σ) = F_{2σ}(z) − F_{2σ}(ρ).
- Value, gradient and Hessian at box centres: exact Ewald/Chowla–Selberg representation, incomplete-gamma-type
  integrals by Arb rigorous quadrature, exponentially small rigorous lattice tails.
- Third derivatives over boxes: direct lattice sum in closed form plus a rigorous counting tail.
- Third-order Taylor model + branch and bound over [0,½]×[0.8125,2]×σ; analytic bound for y ≥ 2;
  local argument at exact ρ (gradient vanishes by symmetry, Hessian positive with explicit third-derivative
  remainder; the float expansion point's offset from √3/2 is carried rigorously, re-run for every recorded slab by
  `local_recheck.py`).
- All arithmetic in Arb ball arithmetic; trusted base: python-flint 0.6.0 (Arb, acb.integral).

## Files
- `submission/PROOF.md`: statement and proof outline. `submission/*.py`: code. `submission/runs/*.jsonl`:
  branch-and-bound records (main run: 47 σ-slabs, 14,275 boxes; replay: 38 slabs, 17,512 boxes; all certified).
- `check_output.txt`: verification summaries, large-y bound, counterexamples, (12,6) sanity check, red-team checks,
  and the exact-ρ local re-check.
- `log.md`: work log.

## Reproduce
```
cd submission && sh run_all.sh        # ~2-4 CPU-hours in total; python-flint 0.6.0, numpy
python3 verify_runs.py                 # checks the shipped runs/ records only (seconds)
python3 local_recheck.py               # local argument at exact rho for every shipped slab (seconds)
```

## Sources
- L. Bétermin, arXiv:2104.09795 (J. Phys. A 2023): https://arxiv.org/abs/2104.09795
- L. Bétermin, Two-dimensional theta functions and crystallization among Bravais lattices, SIAM J. Math. Anal. 48 (2016),
  arXiv:1502.03839: https://arxiv.org/abs/1502.03839
- D. Sun, Disproof of Bétermin's conjecture (2026): https://github.com/moyu474/betermin-conjecture-disproof,
  https://doi.org/10.5281/zenodo.24585656
- S. Luo, J. Wei, arXiv:2212.10727 (incl. Remark 1.3): https://arxiv.org/abs/2212.10727
- X. Blanc, M. Lewin, arXiv:1504.01153 (abstract): https://arxiv.org/abs/1504.01153
- S. Luo, J. Wei, arXiv:2611.19696 (abstract): https://arxiv.org/abs/2611.19696
