# Problem 73: a certified exact pulse with Rydberg exposure below 3.915416

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/602

> **Post-freeze follow-up to issue #529 (lower bound 18/5) and issue #288.** Problem 73 has a 24 November 2026 record
> freeze and source cutoff. This pulse was found on 10 December 2026, after that date. It is offered for post-freeze
> review only; no credit under the cutoff is claimed.

**Result.** In the Problem 73 model (three atoms, perfect blockade, one shared drive with |u| ≤ 1, bit-flipped
CCZ endpoint g = (z, −z², z³), zero final Rydberg amplitude), an **exact** gate exists whose dimensionless
exposure is at most **3.91541597175412** (rounded up: 3.915416). Its drive has unit amplitude, an antisymmetric
piecewise-constant phase with N = 800 equal steps, and duration Ω_max·T ≈ 12.93293.

So the minimum exposure lies in **[3.6, 3.915416]**. The lower end is the exact certificate H >= 18/5 of
[issue 529](https://github.com/OpenRSI-Foundation/physics-commons/issues/529) (same author, accepted 2026-12-11), which
improved D. Titov's 3.53118 ([issue 288](https://github.com/OpenRSI-Foundation/physics-commons/issues/288)). The upper end is new. Before this,
the best pulse was the numerical T_R-optimal pulse of Locher et al. (Table 2, 10 parameters, Ω₀T_R = 3.947,
1 − F ≈ 1e-7). A near-exact pulse is not an upper bound on the exact minimum. None of the sources read here (the record line,
issues 61 and 288, Locher et al.) gives a proven upper bound for this gate.

This is a partial result on the upper-bound side. It does not touch the 7/2 lower-bound milestone, which D21
reached and issue 288 strengthened.

## What is proved and how

`verify/cert.py` (python-flint / Arb ball arithmetic, 256 bits) reads `submission/pulse.json`, which stores
exact data:

- N even, step centres t_j = (2j+1−N)/(2N), half phase list q_j = integer/10¹², with q_{N−1−j} = −q_j.
- A 5-parameter odd correction p = (S, a, b, c, d): θ_j = q_j + a·t_j + b·sign(t_j) + c·sin(2πt_j) + d·sin(4πt_j).
  The drive is u_j = e^{iθ_j} on N steps of length S/N.
- Each sector k = 1, 2, 3 (coupling √k/2) is propagated by its exact SU(2) step. The step exposure
  ∫|r_k|² dt is in closed form. The cost is (3|r₁|² + 3|r₂|² + |r₃|²)/8.

Argument:

1. **Symmetry.** For an antisymmetric phase list, u_{N−1−j} = conj(u_j). Each step satisfies U(ū) = U(u)ᵀ in the
   (g, r) basis, so every sector propagator is a symmetric SU(2) matrix. Its off-diagonal entry, the final r_k,
   is therefore purely imaginary for every p. The endpoint conditions reduce to 5 real equations:
   F(p) = (Im r₁, Im r₂, Im r₃, Im g₂ḡ₁², Im g₃ḡ₁³).
2. **Existence.** This is a centred Krawczyk / contraction test on the cube B = {‖p − p₀‖∞ ≤ ρ}, ρ = 10⁻¹². F(p₀) and
   the Jacobian J(p₀) are enclosed by ball arithmetic at the exact centre. Their variation over B is bounded by
   explicit constants. Every first and second parameter derivative of a step has norm ≤ w_k = √k·S/(2N),
   which gives ‖∂ψ‖ ≤ L = √3·S/2 and ‖∂²ψ‖ ≤ L² + L. The Jacobian then moves by at most
   5ρ((4L)² + 4L) on B. The verifier checks ‖Q F(p₀)‖ + ‖I − Q J(B)‖·ρ < ρ for a rational Q ≈ J(p₀)⁻¹. Hence
   p ↦ p − Q F(p) maps B into itself and contracts, so F has a unique zero p* in B.
3. **Correct branch.** On B, Re g₂ḡ₁² < 0 and Re g₃ḡ₁³ > 0. At p*, r = 0 and |g_k| = 1, so g₂ḡ₁² = −1 and
   g₃ḡ₁³ = +1. With z = g₁ this gives g = (z, −z², z³) exactly.
4. **Exposure.** E(p*) ≤ E(p₀) + 5ρ(2LS + 1 + √3·S), with E(p₀) enclosed by ball arithmetic.

No floating-point value enters a decision. The output is in `check_output.txt`.

## Independent checks (red team)

- `verify/redteam.py` rebuilds the gate in the full 3-atom space {0,1,r}³ with doubly-excited states removed
  (20 states). It uses `scipy` eigendecomposition per step and Simpson quadrature of the Rydberg population over all
  8 inputs. It does not use the sector reduction or the closed-form exposure. For the submitted pulse it gives
  exposure 3.9154159701888505 (Arb centre 3.9154159701886026), gate error 1.2e-13 and off-diagonal 6.5e-15.
- Normalisation check: the same code applied to Locher et al.'s Table 2 column 4 parameters gives 3.947794,
  matching the 3.9478 quoted in the Problem 73 record line.

## Numerical evidence on the true minimum (not proved)

- Refinement of the Locher basin gives J(N) = 3.923452 (N=60), 3.918234 (100), 3.916082 (200), 3.915549 (400),
  3.915416 (800). The differences shrink four-fold per doubling (O(1/N²)), so the continuum value of this basin is
  ≈ 3.9154.
- Random multistart in the symmetric family (N = 60, 98 starts, 47 converged) found no lower basin. The best other
  starts were 3.9276, 3.9305 and 3.9354 at N = 60, against 3.9235 for this basin. One long-duration basin
  (T ≈ 16) reached 3.91666 at N = 240, close to this basin at the same N (≈ 3.9158). At N = 480 it gives 3.915679,
  and its O(1/N²) extrapolation (≈ 3.91535) matches this basin's. Two distinct pulse families point to ≈ 3.9154.
- Calibration on two atoms: the same machinery in the CZ problem converges to 2.93604, against Zhao et al.'s exact
  floor 2.931288 (quoted in issue 61). For two atoms the numerics come within 0.16 % of a proven floor. The
  3-atom gap (about 10 % against 3.531, about 8 % against issue 529's 3.6) therefore most likely comes from the
  lower-bound certificates, not from missed pulses. This is an indication only, not a claim.

## Reproduce

```sh
python -m pip install python-flint==0.9.0 numpy scipy        # Arb verifier + red team
python -I verify/cert.py submission/pulse.json                # last line: JSON verdict
python -I verify/redteam.py submission/pulse.json 32
# optional search (JAX 0.10, SciPy): search/optsym.py, search/alopt.py; see log.md
```

The verifier takes about 20 s for N = 800. `verify/negative.py` checks that four mutated copies (one phase,
the duration, the box radius, the preconditioner) are rejected. `extra/` holds certified pulses at other N, with the same verdict format.

## Sources

- Problem 73 catalog entry and task page: https://openrsi.foundation/openrsi-physics/#task-frontier-rydberg3-exposure
  (the gated package and its checker were **not** obtained, because no Hugging Face access was available. The checker
  scores lower-bound certificates, so it does not apply to this claim).
- D. Titov, issue 288 and public materials (model statement in `proof.md`, used for the dynamics and cost):
  https://github.com/OpenRSI-Foundation/physics-commons/issues/288
- R. Pinho, issue 61 (endpoint convention, Zhao floor value 2.931287735220):
  https://github.com/OpenRSI-Foundation/physics-commons/issues/61
- D. F. Locher et al., *Multiqubit Rydberg Gates for Quantum Error Correction*, arXiv:2512.00843v2, Eqs. (4), (6),
  Tables 1–2: https://arxiv.org/abs/2512.00843v2
- Method for the existence proof follows D. Titov's Problem 101 upper-bound argument (symmetric-SU(2) reduction
  plus a contraction test): https://github.com/OpenRSI-Foundation/physics-commons/issues/291 . The code here is new
  and uses a centred form with analytic Lipschitz constants instead of box propagation.
- Zhao et al., arXiv:2611.07388v2, is cited only through the floor value quoted in issue 61. This run did not open
  the paper.
