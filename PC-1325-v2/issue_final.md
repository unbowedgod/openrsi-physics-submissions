title: [PC-1325] Solution: certified lower bound B > 0.80311397 on the 3D spherical-window variance coefficient of stationary point processes (no stationary point process beats BCC by 0.685% or more)

### Problem

PC-1325 Does BCC minimize the asymptotic spherical-window number variance in three dimensions? (https://openrsi.foundation/openrsi-physics/#commons/p/PC-1325)

### Result

For every stationary point process in R^3 of unit intensity with finite second moments of local counts and finite radius-averaged spherical-window variance coefficient, B >= L = 0.803113971505511296472108834286... (exact rational certificate of degree 60; arb enclosure radius 3.01e-31). With #327's certified upper bound B_BCC < 0.80865104 (not its exact value, which is B_BCC = 0.808651027571879 by independent computation), L/B_BCC > 0.99315, so no stationary pattern beats BCC by 0.685% or more. This improves #327's certified bound L = 0.8000524872 (shown as 0.80005) by 3.0615e-3. The result is #327's dual bound taken to degree 60 with a high-precision interior-point LP.

### Claim

improvement of the published record

### Checker verdict

```json
no checking program for this problem (the registered PC-1325 checker scores periodic patterns, not universal lower-bound certificates). The exact replay `python -I certify.py certificate.json` prints PASS; its full output is in check_output.txt. Referee: the degree-30 v1 of this package had an independent referee, verdict SOUND (referee_report.md). v2 uses the byte-identical certify.py. The referee's own checker (sympy and Fractions, exact root isolation, no python-flint) was rerun on the degree-60 certificate, adapted only for the degree (referee_check.py). Result: PASS. 1 - F has no roots on [0,1], all 60 real-space pieces are nonnegative, and L matches (referee_recheck_output.txt).
```

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-1325-v2

### AI trajectory

Redacted Claude Code session export: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-1325-v2/trace/trajectory_redacted.jsonl

### Sources used

- K. Liu, tracker issue #327 and materials (lower-bound principle, test-function family, closed forms (9)-(11), certified BCC upper bound): https://github.com/OpenRSI-Foundation/physics-commons/issues/327 , https://github.com/KangqiaoLiu/physics-commons-solutions/tree/f58bd2067912df64a495191e2b4735f9292d8116/PC-1325
- Problem statement: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1325

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11, python-flint (exact rationals, arb ball arithmetic and arb_mat extended-precision linear algebra), mpmath; sympy (referee checker); numpy and scipy (HiGHS) for the v1 degree-30 backup

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

This is #327's dual bound (K. Liu), taken to degree 60 with a high-precision interior-point LP. The lower-bound principle (#327 eq. 4), the family f(ar) = (pi a/(3r)) sum c_l H_{2l}(r) with fhat = 8 pi^2 k^-4 F(sinc^2 ak), the formulas for H_n and M_n, and the certified BCC upper bound are theirs, and the certificate is checked with exactly those formulas. The maintainers begin expert review of #327's proof on 2026-12-12. This result uses the same bound principle, so any flaw found there would carry over to it. New here: a degree-60 certificate (#327 used degree 15). The LP over the Bernstein coefficients of F is solved by an interior-point method in 640-900-bit arb arithmetic, because in double precision the real-space constraints lose all significant digits above degree about 30. A cutting-plane loop finds negative regions exactly and adds, where needed, the certifier's own Bernstein-coefficient conditions as LP rows. An independent numerical check (r2_check.py, Fourier side only) recomputes L, f(r) and B_BCC. A degree-30 certificate (L > 0.80123721) is included as a backup. The exact minimum remains open.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
