title: [Problem 12] Solution: certified I_c > 0 for BB84 at q = 0.12582 and two-Pauli at q = 0.12520 (180-qubit symmetric inputs)

### Problem

Problem 12 Certified lower bounds on Pauli-channel quantum-capacity thresholds (https://openrsi.foundation/openrsi-physics/#task-bb84-capacity-threshold-v2)

### Result

Explicit rank-two inputs on the symmetric subspace of 180 qubits (mod-3 Dicke combs in the Pauli-Y eigenbasis) have rigorously certified positive coherent information: BB84 at q = 6291/50000 = 0.12582 (I_c in [1.4830e-7, 1.5404e-7] bits) and two-Pauli at q = 313/2500 = 0.12520 (I_c in [5.9520e-8, 6.4705e-8] bits). This raises the record lines 0.1198803 and 0.1193415 (Huang et al. 2026, 40 qubits) by +0.0059 each.

### Claim

improvement of the published record

### Checker verdict

```json
The official Problem 12 checker could not be run: the Hugging Face package is gated and returned HTTP 401 without a token. Our standalone interval certifier (code/cert.py) gives:
{"valid": true, "channel": "bb84", "q": "6291/50000", "n": 180, "Ic_bits_lower": 1.4830e-07, "Ic_bits_upper": 1.5404e-07}
{"valid": true, "channel": "twopauli", "q": "313/2500", "n": 180, "Ic_bits_lower": 5.9520e-08, "Ic_bits_upper": 6.4705e-08}
```

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P12-v2

### AI trajectory

Redacted Claude Code session export: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P12-v2/trace/trajectory_redacted.jsonl

### Sources used

Agarwal, Kalra, Lee, Sinha, arXiv:2605.09138 (https://arxiv.org/abs/2605.09138); Ahmed, Bhalerao, Lee, Leditzky, Leung, Schaeffer, Smith, arXiv:2609.39747 (https://arxiv.org/abs/2609.39747), eq. (4); Huang et al., arXiv:2610.24944 (https://arxiv.org/abs/2610.24944) and https://github.com/BakeLab/Epi-results/tree/main/mathematics/quantum-capacity (record states, used as a cross-check); Physics Commons issue #55 (https://github.com/OpenRSI-Foundation/physics-commons/issues/55).

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11 (NumPy, SciPy, mpmath, python-flint/Arb).

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

Claim detail: improvement of the published record lines (Huang et al. 2026: 0.1198803 BB84, 0.1193415 two-Pauli). For two-Pauli, 0.12520 is the highest certified value we know of. For BB84, 0.12582 is below the archived benchmark acceptance at q = 0.130 reported in issue #55, so for BB84 this is a different, weaker certificate, not a new best. Both are below the proposed L3/L4 lines (0.130 / 0.135); the exact thresholds remain open.

(1) Frame: the pole of the symmetric codes is the Y axis. After relabelling Y <-> Z, both channels are phase-covariant Pauli channels, so sector blocks follow exactly from Schur-Weyl (Ahmed et al. eq. 4) with a conserved charge. (2) Certificate: every float kernel term is nonnegative, so it has a rigorous relative-error bound; eigenvalues are enclosed with Arb via Weyl and Ostrowski bounds; all sectors and output levels are included. (3) Cross-checks: brute-force 2^M agreement (M <= 6), an exact-rational closed-form kernel (7e-14), and the published Epi 40-qubit states, which evaluate to I_c = +6.7e-6 / +5.7e-6 at their record points with our code. (4) The witnesses are in our own exact format (Y-basis dyadic rationals) plus a Z-basis export in the Epi file layout; they may need converting to the official checker's format, which we could not see. (5) Thresholds of this code family by size: n = 90 0.12428 / 0.12335, n = 130 0.12536 / 0.12431, n = 180 0.12583 / 0.12521; the gains are shrinking, and the n = 180 runs were still rising slowly when stopped. Richer families (rank 3-4) and n >= 240 were not tried.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
