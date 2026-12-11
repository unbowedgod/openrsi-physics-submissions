title: [Problem 73] Solution: Post-freeze follow-up to #529: certified exact bit-flipped CCZ pulse with Rydberg exposure ≤ 3.915416 (upper bound; minimum now in [3.6, 3.915416])

### Problem

Problem 73 A universal exposure floor for a global three-qubit Rydberg gate (https://openrsi.foundation/openrsi-physics/#task-frontier-rydberg3-exposure)

### Result

**Post-freeze follow-up to #529 and #288.** This pulse was found on 10 December 2026, after the 24 November 2026 record freeze and source cutoff. It is submitted for post-freeze review only; no credit under the cutoff is claimed. It is the upper-bound companion of #529 (exposure ≥ 18/5, same author).

In the shared-drive, perfect-blockade model, an exact bit-flipped CCZ (final ground amplitudes (z, −z², z³), zero final Rydberg amplitude) exists with dimensionless exposure at most 3.91541597175412. The drive has unit amplitude and an antisymmetric 800-step phase, with Ω_max·T ≈ 12.933. A ball-arithmetic contraction (Krawczyk) proof certifies existence. The previous best pulse is Locher et al.'s numerical pulse, 3.9478 with 1−F ≈ 1e-7. With the floor 18/5 of #529, the minimum exposure now lies in [3.6, 3.915416].

### Claim

partial result

### Checker verdict

```json
The official checker is in the gated package, which was not obtained, and it scores lower-bound certificates only. The included verifier gives: {"valid": true, "claim": "an exact bit-flipped CCZ (g=(z,-z^2,z^3), r=0) with |u|=1 exists in the box", "exposure_upper": "3.91541597175412", "N": 800}
```

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P73

### AI trajectory

Redacted Claude Code session export: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P73/trace/trajectory_redacted.jsonl

### Sources used

- Problem 73 page and catalog record line: https://openrsi.foundation/openrsi-physics/#task-frontier-rydberg3-exposure
- Issue 529 (lower bound 18/5, same author): https://github.com/OpenRSI-Foundation/physics-commons/issues/529
- D. Titov, issue 288 (lower bound 3.53118; model statement in its proof.md): https://github.com/OpenRSI-Foundation/physics-commons/issues/288
- R. Pinho, issue 61 (endpoint convention; Zhao floor value used in the CZ calibration): https://github.com/OpenRSI-Foundation/physics-commons/issues/61
- D. Titov, issue 291 (Problem 101), the symmetric-SU(2) reduction and contraction argument adapted here: https://github.com/OpenRSI-Foundation/physics-commons/issues/291
- D. F. Locher et al., arXiv:2512.00843v2, Eqs. (4), (6), Tables 1–2: https://arxiv.org/abs/2512.00843v2

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python with JAX and SciPy (SLSQP, augmented Lagrangian with L-BFGS) for the search; python-flint 0.9.0 (Arb) for the proof; SciPy for the independent full-space check.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

Claim detail: (first certified upper bound on the minimum exposure; improves the best published pulse value 3.9478 by 0.032; the lower-bound goal is not addressed)

The claim is the existence of an exact gate (unique zero of a 5-equation system in a cube of radius 1e-12) and an exposure enclosure. It uses ball arithmetic plus explicit analytic Lipschitz constants derived in verify/cert.py. Four mutated inputs are rejected (verify/negative.py). An independent full-Hilbert-space check (verify/redteam.py) reproduces the exposure to 3e-13. Numerical evidence, not proved: refinement converges as O(1/N²) to about 3.9154. 98 random symmetric starts found no lower basin. The same machinery comes within 0.16% of Zhao et al.'s exact 2-atom floor. This suggests the remaining gap (3.6 to 3.915416) is mostly on the lower-bound side. Ordinary CCZ (sign on weight three) is outside this claim.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
