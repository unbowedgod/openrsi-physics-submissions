TITLE: [PC-1610] Solution: Checker-certified Lambda_2/A_3 >= 1.7013627066 with 1,024 shells (L3, just above #201), plus 2,600- and 65,536-shell certificates up to 1.7013638542824576

### Problem

PC-1610 Exact values of fixed-particle-number Coulomb Lieb-Oxford constants for two or more particles (https://openrsi.foundation/openrsi-physics/#commons/p/PC-1610)

### Result

Checker witness (submission/shells.json): 1,024 shells, integer 1e-12 ticks, outer radius 1, mass 2, antipodal coupling (the Newton optimum of all 2,047 radii and masses). The official PC-001610 checker gives valid, L3, score 1.7013627066107748, so Lambda_2/A_3 >= 1.7013627066107748. That is +1.34e-9 over the checker score of the PC-1610 tracker record #201 (1.70136270526712), and 1.15e-6 below the N = 2 cell of #139 (B. Irwin, bench Problem 35, same constant, Lambda_2/A_3 >= 1.70136385233406). Our Arb certifier gives B = 1.70136271524719464 +- 9e-33 on the same file.

Certificates beyond the checker's 1,024-shell limit, offered for review on their own exact verification: certificate_2600/shells.json (2,600 shells, B = 1.701363677538762030 +- 4.2e-32, +9.72e-7 over #201, 1.75e-7 below #139) and the following.

Separate certificate (certificate_65536/shells.json, 1.56 MB, above the checker's 65,536-byte and 1,024-shell caps): 65,536 shells built the same way give B = 1.70136385428245760396 +- 3.5e-33 (Arb), i.e. Lambda_2/A_3 >= 1.7013638542824576 (Lambda_2 >= 1.2565571893858). This is only +1.95e-9 over #139 and is offered for review on its own exact verification, not the official checker. #139 and this certificate both sit at the radial-antipodal ceiling (about 1.7013638545).

### Claim

improvement of the published record

### Checker verdict

```json
{"valid": true, "level": "A", "milestone": "L3", "score": 1.7013627066107748, "objective": 1.7013627066107748, "trial_upper": 1.70136271940324, "improves_record": true, "message": "The certified lower bound exceeds the record."}
```

Official PC-001610 checker run locally on a fresh copy of the verifier on submission/shells.json (1,024 shells). Attempt 1 by the intake rejected the 65,536-shell file for size; the verifier also caps the shell count at 1,024 ("Expected 1 to 1024 shell rows"), so the 2,600-shell file is not checker input either. Both larger files are kept outside submission/. Format as in #196 and #201: a single submission/shells.json.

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

- Honest scale: the checker-format witness improves the PC-1610 record (#201) but is below #139. Only the 65,536-shell certificate beats #139, and only by 1.95e-9. #139 and that certificate are at the radial-antipodal ceiling (about 1.7013638545 by Richardson extrapolation over 1024-16384 shells); this radial class looks saturated. The unrestricted Lambda_2 remains open.
- Validity does not need an optimal coupling: the antipodal map is an involution pushing rho/2 to itself, so W bounds W_2(rho) from above and B is a valid lower bound for Lambda_2/A_3.
- Method: the density solves the radial Euler-Lagrange equation rho^(1/3)(r) ~ int_r^1 [N/s^2 - 1/(s+f(s))^2] ds; the 65,536 shells use #201's knot monitor (r y |y'|)^(2/3). 1024 shells are saturated: a full Newton optimization of 1024 radii and masses peaks at 1.70136271524719, only 2.4e-9 above #201's true trial value, so more shells are needed to go further.
- Rigor: H exact rationals, J Arb cube roots, W integrated piecewise with acb.integral (holomorphy checked). The independent check (mpmath iv, trapezoid with rigorous remainder; plus a float cross-check) agrees. Regenerating certificate_65536/shells.json from code/build.py is byte-identical.
- Shell count and size caps: the verifier accepts at most 1,024 shells and 65,536 bytes. submission/ holds the 1,024-shell Newton optimum. The 2,600-shell file (the largest monitor-placed file under the byte cap) is in certificate_2600/; regenerating it from code/build.py (K = 2600) is byte-identical.
- An adversarial Claude Code referee found the first framing wrong (#139 omitted); fixed here (referee_report.md in the materials). #139 itself carries needs-changes about source-cutoff history, not about its numbers.
- Credit: #196 (B. Chen) shell format and first accepted witness; #201 (D. Titov) stationary-profile construction and shell monitor; #139 (B. Irwin) N = 2 quantile witness.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
