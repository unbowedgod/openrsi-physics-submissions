title: [PC-1199] Solution: Certified positive gaps of the dual transfer matrix for t <= 10, uniformly in sigma >= 4 and hbar (partial result)

### Problem

PC-1199 Uniform-in-time positive spectral gap of the dual transfer matrix in the self-dual kicked Ising model (https://openrsi.foundation/openrsi-physics/#commons/p/PC-1199)

### Result

Computer-assisted bounds on Delta(t; sigma, hbar) at finite t, in complex disc arithmetic with a-priori rounding bounds (one floating-point rank step with a wide margin; see Notes). All lower bounds are positive.
- For every t <= 10, one certificate holds for all sigma >= 4 and all real hbar. For example, Delta(8) is in [0.058750, 0.058759] and Delta(10) in [0.073219, 0.073231], so min_{t<=10} Delta >= 0.05875 there. For t <= 8 there is also a certificate for all sigma >= 3.
- Certified intervals at 60 points (sigma, hbar) for each t <= 8 (480 in all) and at 5 points for t = 9.
- The +1/-1 counts of BKP Table I are certified for t <= 10, which makes lim_L K_bar(t, L) rigorous for even t <= 10.
This is finite-t evidence; the uniform-in-t statement stays open.

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (the catalog's checker is a Lean statement of the full uniform-in-t conjecture, which this partial result does not address; its task package was not accessed)
```

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-1199

### AI trajectory

Redacted Claude Code session export: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-1199/trace/trajectory_redacted.jsonl

### Sources used

- B. Bertini, P. Kos, T. Prosen, Exact Spectral Form Factor in a Minimal Model of Many-Body Quantum Chaos, PRL 121, 264101 (2018), https://arxiv.org/abs/1805.00931
- A. Flack, B. Bertini, T. Prosen, Statistics of the Spectral Form Factor in the Self-Dual Kicked Ising Model, PRR 2, 043403 (2020), https://arxiv.org/abs/2009.03199
- Physics Commons catalog entry, https://openrsi.foundation/openrsi-physics/data/commons_founding.json

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11 with numpy, scipy (LAPACK/ARPACK) and mpmath.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

- Rigour model: midpoint-radius complex disc arithmetic with a-priori rounding bounds (IEEE double, round-to-nearest, standard BLAS error model), not directed rounding. One step is plain floating point: the rank of the exact eigen-operators per block, by SVD. Its margin is all singular values >= 0.915 with none in (0, 1e-6], against entry errors near 1e-13 (submission/REPORT.md 3.4).
- The eigenvalues +-1 rest on exact integer eigen-operators plus Gershgorin counting. The step "counts hold for all sigma > 0 and hbar" uses BKP Prop. 1-2.
- Not covered: finite sigma < 3 between grid points (no Lipschitz covering), t >= 11, and t = 9, 10 at finite sigma apart from the listed t = 9 points.
- Independent checks: a separate numerical implementation (and the full 4^t matrix for t <= 5) lies inside the certified interval at all 485 points and at 4 sample points of every strong-disorder certificate; a clean replay of 424 points and 9 strong-disorder certificates is bit-identical (same machine). Read submission/REPORT.md first.
- Model checked end to end: E|Tr U^t|^2, computed exactly from the catalog's definition, equals Tr T^L to 4e-15 for all four sign choices (t <= 4, L <= 5).
- Side remark for PC-1200: its catalog text says the even-t value 2t + 1 is conjectured, but BKP state it only for even t > 11. The certified values at t = 6, 8, 10 (13 + 2(-1)^L, 18, 22 + 2(-1)^L) differ from 2t + 1.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
