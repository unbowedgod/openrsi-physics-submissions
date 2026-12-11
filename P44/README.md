# Problem 44 (rydberg-robust-cz): validated existence of exact amplitude-robust CZ gates at T = 14.3187373

## Result

- **Theorem (computer-assisted, Arb ball arithmetic + Krawczyk operator).** For each line below there is an
  explicit box of phase profiles. Each box contains a pulse that implements an **exact** CZ gate (up to the single-qubit Z
  phase θ, with zero Rydberg leakage). The gate is also **exactly first-order robust** to independent constant amplitude errors on
  either atom. Model: ideal blockade, global drive, |Ω(t)| = 1, M equal piecewise-constant segments:

  | M | duration T (exact rational) | Krawczyk radius | max \|K(X) − c\| | status |
  |---|---|---|---|---|
  | 2048 | 35797/2500 = 14.3188 | 2e-12 | 5.5e-13 | proved |
  | 16384 | 7159369/500000 = 14.318738 | 2e-13 | 5.9e-14 | proved |
  | 32768 | 1145499/80000 = 14.3187375 | 5e-14 | 7.9e-15 | proved |
  | 65536 | 143187373/10000000 = **14.3187373** | 1e-14 | 6.6e-16 | proved |

  Consequence: **T_min,exact ≤ 14.3187373** for exact zero-error first-order amplitude-robust global CZ gates.
  Together with Tsuoka's interval-certified lower bound T_min,exact > 14.3175 ([#90](https://github.com/OpenRSI-Foundation/physics-commons/issues/90)),
  this gives the first rigorous two-sided bracket **14.3175 < T_min,exact ≤ 14.3187373**. Until now the upper side was only
  a numerical shooting estimate (14.318737248575, #90; our proven value is 5.2e-8 above it). The reviewer of #90 asked for a validated existence proof, and #90
  lists it as open.
- **Checker-format pulse** (`submission/pulse.json`): 16384 segments, exact duration 7159369/500000 = 14.318738,
  integer scale 8.192e17, 936,078 bytes (< 1 MiB). Our own Arb check in the full two-atom model gives gate errors ≤ 9.9e-15,
  Rydberg amplitudes ≤ 4.2e-15 and error derivatives ≤ 1.7e-14. It needs none of the checker's tolerances. It is
  5.03e-7 shorter than the shortest checker-accepted pulse (14.318738503, #153), which saturates the tolerances.
  **The official checker was not run.** The task package is gated and we had no access. Every public submission used 2048
  segments, so the checker may cap the segment count. If it does, this pulse is not checker-valid, but the theorem above
  does not depend on the checker.
- L3 (T < 14.315) and L4 (T ≤ 13.50) were already proved unattainable in #90 and #153, so no milestone above L2 is claimed.

## Method

1. **Model and equations** (`code/model.py`). Single atom, H = (α/2)[[0, e^{iφ}],[e^{−iφ}, 0]], h = ⟨0|U|0⟩, p = ⟨1|U|0⟩,
   ′ = d/dα. The exact robust CZ is equivalent to F = 0 for 11 real equations. At α = 1 and α = √2 these are Re p, Im p,
   Im(h̄h′), Re p′, Im p′. The twelfth is Im(h(√2) h̄(1)²) = 0, together with the sign condition Re(h(√2) h̄(1)²) < 0.
   (p = 0 ⇒ |h| = 1 ⇒ Re(h̄h′) = 0 by unitarity, so these force h′ = p′ = 0.)
   The reduction from two atoms with independent errors ε1, ε2 works as follows. In the |11⟩ block,
   H = ½(e^{iφ}|11⟩⟨v| + h.c.) with v = a1|r1⟩ + a2|1r⟩. The common-mode error is the α-derivative at α = √2. The
   antisymmetric error couples |11⟩ only to the dark state |D⟩, which is stationary. Its first-order amplitude is
   −(i/2√2)∫e^{−iφ}c₁₁dt = c_W(T)/2, which vanishes exactly when there is no leakage. This matches the reduction stated in #90.
2. **Pulse construction** (`code/newton.py`). Start from the public PMP phase profile of #90 (`pmp_best.txt`, T = 14.318737251,
   1024 samples). Interpolate it to M segments, add 30 Legendre modes and solve F = 0 at the target T by minimum-norm
   Gauss–Newton (|F| ≈ 1e-14).
3. **Existence proof** (`code/krawczyk.py`, python-flint/Arb, 128 bits). The unknowns are the coefficients of the Legendre
   modes P1…P11 added to the stored phases (P0 is the global-phase gauge). Three ball-arithmetic Newton steps bring the
   centre to |F| ≈ 1e-29. F and its Jacobian are then enclosed over the box X = c ± r by forward-mode propagation in ball
   arithmetic. The Krawczyk test K(X) ⊂ int X proves a unique exact zero in X. The sign condition is checked over the
   same box.
4. **Independent checks.**
   - `code/verify_full.py`: Arb jets in (ε1, ε2) for the full two-atom model, with closed-form segment unitaries and no
     α-reduction. At the proof centres all residuals (gate, leakage, both error derivatives) are ≤ 4e-29.
   - `code/redteam.py`: a float model of the eight two-atom states, with two integrators (scipy `expm` per segment and
     DOP853 with rtol = 1e-13) and Richardson finite differences in ε1 and ε2. The results agree to the float noise floor.
   - `code/check_pulse.py`: an Arb full-model check of integer-format pulses. To calibrate it, we ran it on the accepted
     pulses of #90 and #153 and reproduced their official verdict values (derivative 1.95e-13 against the official
     2.15e-13; state error 1.0e-5 and derivative 8.2e-9 against the official 1e-10 squared error and 9.98e-9).

## What is proved and what is not

- Proved, assuming correct Arb arithmetic: exact robust CZ pulses exist at the durations marked "proved" above, with
  |Ω| = 1 and real phases in the stated boxes. Hence T_min,exact ≤ 14.3187373.
- Not proved: the exact optimum and uniqueness. The lower bound on the exact problem stays at 14.3175 (#90). A probe
  with the dual family of #90 gives LB = 1.00036 at T = 14.318 but 0.99976 at T = 14.3185 for the worst phase. That
  family therefore seems to saturate near 14.3183, so closing the bracket needs a stronger relaxation. No new lower bound
  is claimed.
- Not verified: the official checker verdict on `submission/pulse.json`.

## Reproduce

Requires Python 3.12, numpy, scipy and python-flint 0.8.0.
```
python code/krawczyk.py proof/pulses/phi_M65536_T14.3187373.json 143187373 10000000 1e-14 128   # ~35 min, prints verdict JSON
python code/verify_full.py proof/pulses/phi_M65536_T14.3187373.json proof/records/rec_M65536_T14.3187373.json
python code/krawczyk.py proof/pulses/phi_M32768_T14.3187375.json 1145499 80000 5e-14 128      # ~8 min
python code/check_pulse.py submission/pulse.json
python code/redteam.py proof/pulses/phi_M2048_T14.3188.json expm dop853
# rebuild a pulse from the #90 PMP profile (public repo king-p3nguin/physics-commons-p44-rydberg-robust-cz, pmp_best.txt):
python code/newton.py pmp_best.txt 32768 14.3187375 30 phi.json   # replayed from scratch, see log.md
python code/export_pulse.py proof/pulses/phi_M16384_T14.318738.json 7159369 500000 submission/pulse.json
```
All outputs are in `proof/outputs/`.

## Sources (all opened)
- Kazuki Tsuoka, Physics Commons issue #90 and repository king-p3nguin/physics-commons-p44-rydberg-robust-cz. We used its
  PMP phase profile `pmp_best.txt` as a warm start, its lower bounds, and its generate_certificates.py for the lower-bound probe.
  https://github.com/OpenRSI-Foundation/physics-commons/issues/90
- Benedict Irwin, issue #153 and repository BenedictIrwin/openphysics-rydberg-cz: the record pulse and its checker verdict,
  used for calibration. https://github.com/OpenRSI-Foundation/physics-commons/issues/153
- Demetrio Belenky, issue #234 and repository radiatus-generis/physics-commons-problem-44.
  https://github.com/OpenRSI-Foundation/physics-commons/issues/234
- Problem 44 catalog entry: https://openrsi.foundation/openrsi-physics/data/commons.json (record line: Jandura, Thompson,
  Pupillo, PRX Quantum 4, 020336 (2023), https://doi.org/10.1103/PRXQuantum.4.020336, cited there; we did not open the paper).
