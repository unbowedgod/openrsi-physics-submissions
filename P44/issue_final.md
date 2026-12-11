title: [Problem 44] Solution: validated existence of exact amplitude-robust CZ pulses at T = 14.3187373 (rigorous bracket 14.3175 < T_min,exact ≤ 14.3187373)

### Problem

Problem 44 Short amplitude-robust global Rydberg CZ gates (https://openrsi.foundation/openrsi-physics/#task-rydberg-robust-cz)

### Result

An interval-arithmetic (Arb) Krawczyk proof shows that an exact zero-error CZ exists at duration T = 143187373/10000000 = 14.3187373. The gate is exact up to the single-qubit Z phase, has zero leakage, and is exactly first-order robust to independent amplitude errors on either atom. The pulse is global and phase-only (|Ω| = 1) with M = 65536 equal segments. Proofs also pass at M = 32768 (T = 14.3187375), M = 16384 (T = 14.318738) and M = 2048 (T = 14.3188). This turns the numerical shooting estimate of #90 (14.318737248575), which that issue's review asked to be validated, into a rigorous upper bound 5.2e-8 above it. With the lower bound of #90 it gives the first rigorous bracket 14.3175 < T_min,exact ≤ 14.3187373. Separately, `submission/pulse.json` is a 16384-segment integer-format pulse at exactly 7159369/500000 = 14.318738. Our own Arb full-model check gives gate errors ≤ 1e-14 and derivatives ≤ 1.7e-14. That pulse is 5.03e-7 shorter than the shortest accepted pulse (#153) and uses none of the checker's tolerances. It has not been run through the official checker (see Notes).

### Claim

partial result

### Checker verdict

```json
not run. The task package (tests/check.py) is gated on Hugging Face and no token was available. Instead, check_output.txt gives our Arb full-model check (code/check_pulse.py) of submission/pulse.json. That check reproduces the official verdict values of the #90 and #153 pulses (derivative 1.95e-13 against the official 2.15e-13; state error 1.0e-5 and derivative 8.2e-9 against the official 1e-10 squared error and 9.98e-9). We would welcome the maintainers' official run on submission/pulse.json.
```

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P44

### AI trajectory

Redacted Claude Code session export: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P44/trace/trajectory_redacted.jsonl

### Sources used

- K. Tsuoka, issue #90 and https://github.com/king-p3nguin/physics-commons-p44-rydberg-robust-cz. We used its PMP phase profile pmp_best.txt as the warm start and quote its lower bounds; we also probed its dual-certificate generator.
- B. Irwin, issue #153 and https://github.com/BenedictIrwin/openphysics-rydberg-cz. Its record pulse and official verdict served for calibration.
- D. Belenky, issue #234 and https://github.com/radiatus-generis/physics-commons-problem-44
- Problem 44 catalog entry, https://openrsi.foundation/openrsi-physics/data/commons.json. It cites the record line in Jandura, Thompson, Pupillo, PRX Quantum 4, 020336 (2023), https://doi.org/10.1103/PRXQuantum.4.020336, which we cite through the catalog and did not open.

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.12, NumPy, SciPy, python-flint 0.8.0 (Arb), mpmath.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

Claim detail: It is a rigorous upper bound on the exact robust-gate speed limit, and it extends #90 by settling one of the items #90 lists as open. The exact optimum and uniqueness remain open. No new lower bound is claimed. The milestone stays L2, since L3 and L4 were already proved unattainable in #90 and #153.

- What is proved: the existence of the exact robust pulses listed above, assuming correct Arb ball arithmetic. The proof uses the single-atom reduction at couplings 1 and √2 (also used in #90). We re-derived it: the antisymmetric error couples |11⟩ only to the dark state, with first-order amplitude c_W(T)/2. We also checked it independently in the full two-atom model with jets in (ε1, ε2) and no reduction, where all residuals at the proof centres are ≤ 4e-29. A float model with two integrators (expm and DOP853) agrees as well.
- Segment count: every public accepted pulse has 2048 segments, so the official checker may cap M. If it does, submission/pulse.json is not checker-valid, but the existence theorem does not depend on the checker. The file is 936,078 bytes, under 1 MiB.
- Lower bound: a probe with the dual family of #90 certifies the worst phase at T = 14.318 (LB 1.00036) but not at 14.3185 (0.99976). Closing the bracket therefore seems to need a stronger relaxation. This is a numerical observation, not a claim.
- All work was done after reading #90, #153 and #234, and it builds on #90's warm start and lower bound.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
