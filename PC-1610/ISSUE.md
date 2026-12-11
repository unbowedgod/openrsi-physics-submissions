TITLE: [PC-1610] Solution: Certified Lambda_2/A_3 >= 1.7013638542824576 from a 65,536-shell radial witness (a thin gain: +1.95e-9 over #139, +1.149e-6 over #201)

### Problem

PC-1610 Exact values of fixed-particle-number Coulomb Lieb-Oxford constants for two or more particles (https://openrsi.foundation/openrsi-physics/#commons/p/PC-1610)

### Result

A 65,536-shell radial witness (integer 1e-12 ticks, outer radius 1, mass 2) with the antipodal coupling has trial ratio B = (D/2 - W)/(A_3 int rho^(4/3)) = 1.70136385428245760396 +- 3.5e-33 (Arb), so Lambda_2/A_3 >= 1.7013638542824576 (Lambda_2 >= 1.2565571893858). The gain is thin. Over the best public certified value, the N = 2 cell of #139 (B. Irwin, bench Problem 35, same constant; official checker: C(2) >= 1.256557187946811, i.e. Lambda_2/A_3 >= 1.70136385233406), it is only +1.95e-9 (+1.44e-9 in Lambda_2). The +1.149e-6 holds only against the PC-1610 tracker record #201 (1.70136270526712); #196 (1.7013605406392474) is lower still. Our 1024-shell fallback (1.70136271524719) is below #139 and improves on #201 only. #139 and this witness both sit at the radial-antipodal ceiling (about 1.7013638545).

### Claim

improvement of the published record

### Checker verdict

Official checker not run (the PC-001610 verifier is gated, HTTP 401, no token). No official verdict is claimed. Our own certifier (python-flint Arb) and an independent mpmath-interval implementation reproduce the official checker enclosures of #196 and #201 on their deposited files; on our file they give B in [1.7013638540984, 1.7013638542825]. Format as in #196 and #201: single submission/shells.json. The official checker may cap the shell count at 1024 (the evidence is only that #201's generator limits itself to 1024; no public text states a cap). If it does, this 65,536-shell certificate exceeds the cap and is offered for review on its own exact verification.

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-1610

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-1610/trace

### Sources used

- M. Seidl, S. Vucković, P. Gori-Giorgi, Mol. Phys. 114, 1076 (2016), https://arxiv.org/abs/1508.01715 (lambda definition, radial co-motion Eq. A10, Table I sanity values, bound 1.701052)
- M. Rosenzweig, https://arxiv.org/abs/2608.17155 (attainment, strict monotonicity in N)
- S. Di Marino, R. Lelotte, https://arxiv.org/abs/2607.11440 (compact support of fixed-N optimizers)
- M. Lewin, E. H. Lieb, R. Seiringer, https://arxiv.org/abs/2203.12473
- Issue #196 (B. Chen), https://github.com/OpenRSI-Foundation/physics-commons/issues/196 ; repository https://github.com/bochencs/pc1610-lieb-oxford-bound (shell format, first checker-accepted witness)
- Issue #201 (D. Titov), https://github.com/OpenRSI-Foundation/physics-commons/issues/201 ; https://github.com/DTitovAI/physics-commons-research/tree/c26cbc68c7cf/pc-1610 (stationary-profile construction and shell monitor that this work extends; PC-1610 tracker record)
- Issue #139 (B. Irwin, bench Problem 35, task lieb-oxford-finite-n), https://github.com/OpenRSI-Foundation/physics-commons/issues/139 ; https://github.com/BenedictIrwin/openphysics-lieb-oxford/tree/a2e4b614d381 (submission/N2.json; best public certified value before this work)

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11, NumPy, SciPy, autograd, mpmath (interval arithmetic), python-flint 0.9 (Arb, acb.integral).

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

- Honest scale: the improvement is at the 1e-9 level over the best public certified value (#139). Both witnesses are at the radial-antipodal ceiling (about 1.7013638545 by Richardson extrapolation over 1024-16384 shells); this radial class looks saturated. The unrestricted Lambda_2 remains open.
- Validity does not need an optimal coupling: the antipodal map is an involution pushing rho/2 to itself, so W bounds W_2(rho) from above and B is a valid lower bound for Lambda_2/A_3.
- Method: the density solves the radial Euler-Lagrange equation rho^(1/3)(r) ~ int_r^1 [N/s^2 - 1/(s+f(s))^2] ds; the 65,536 shells use #201's knot monitor (r y |y'|)^(2/3). 1024 shells are saturated: a full Newton optimization of 1024 radii and masses peaks at 1.70136271524719, only 2.4e-9 above #201's true trial value, so more shells are needed to go further.
- Rigor: H exact rationals, J Arb cube roots, W integrated piecewise with acb.integral (holomorphy checked). The independent check (mpmath iv, trapezoid with rigorous remainder; plus a float cross-check) agrees. Regenerating submission/shells.json from code/build.py is byte-identical.
- 1024-shell fallback in alt_1024/: +9.98e-9 over #201's recorded score, 1.14e-6 below #139; label it an improvement over #201 only.
- An adversarial Claude Code referee found the first framing wrong (#139 omitted); fixed here (referee_report.md in the materials). #139 itself carries needs-changes about source-cutoff history, not about its numbers.
- Credit: #196 (B. Chen) shell format and first accepted witness; #201 (D. Titov) stationary-profile construction and shell monitor; #139 (B. Irwin) N = 2 quantile witness.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
