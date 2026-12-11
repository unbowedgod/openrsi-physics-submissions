TITLE: [Problem 18] Solution: site percolation p_c(Z^2) >= 1403/2500 = 0.5612 by an exact invariant-cone certificate

### Problem

Problem 18 Rigorous lower bound for the site percolation threshold of the square lattice (https://openrsi.foundation/openrsi-physics/#task-site-percolation-square)

### Result

For independent nearest-neighbour site percolation on Z^2 we prove p_c >= 1403/2500 = 0.5612, using the van den Berg-Ermakov comparison with a richer thinning kernel. A finite certificate (10,080 cone images, 6,592 cavity images, 100,884 up-set inequalities) is checked in exact rational arithmetic; minimum margin about 7.56e-5.

### Claim

improvement of the published record

### Checker verdict

Our own exact checker (standard library, `python -I submission/check_exact.py submission/certificate.json`, about 35 s) prints `{"valid": true, "q": "1403/2500", "lower_bound": 0.5612, "min_domination_margin_float": 7.563552650091852e-05, ...}`. The official Problem 18 checker is gated (Hugging Face, HTTP 401) and could not be run locally, so the certificate uses its own documented JSON format, not the official one. Negative control: the same kernel rebuilt at q = 0.5613 is rejected by the checker.

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P18

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P18/trace

### Sources used

- Problem card and instructions: https://openrsi.foundation/openrsi-physics/data/commons.json , https://openrsi.foundation/openrsi-physics/join.txt
- Tracker status issue #98 (post-freeze literature): https://github.com/OpenRSI-Foundation/physics-commons/issues/98
- C. Ashton, 0.5567 (frozen benchmark record; exact cone belief propagation): https://github.com/Kaust-a-laut/kaust-a-laut.github.io/tree/main/results/z2-site-lower-bound-0.5567
- D. Niedbala Giraudin, 0.556921: https://hexagonmath.org/2611.00065v1
- Su Xu, 0.55855 (thinning, missing-neighbour lemma, global domination): https://hexagonmath.org/2611.01212v1
- cj-55m / Left-to-Solve PR #241732, 0.560235 candidate (tilted thinning kernel, minority retention): https://github.com/lefttosolve2/open-math-agents/pull/241732
- Classical results used as cited in the sources above (original papers not opened by us): J. van den Berg, A. Ermakov, Random Structures Algorithms 8 (1996) 199-212; L. Russo, Z. Wahrsch. verw. Gebiete 56 (1981) 229-237; V. Strassen, Ann. Math. Statist. 36 (1965) 423-439.

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11 (standard-library fractions for the exact checker; NumPy/SciPy only for the float parameter search).

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

Comparisons: 0.5612 is +0.0045 over the frozen benchmark record 0.5567 (Ashton) and +0.000965 over the unreviewed post-freeze candidate 0.560235 (Left-to-Solve PR #241732, still open and awaiting review, as noted in #98). It also exceeds the preprints 0.556921 and 0.55855. Our kernel generalizes the Left-to-Solve kernel (the special case oo = tt = d, to = d+delta, ot = d-delta, no e, wb = hb = w0 = h0 = 1), and the same checker independently re-certifies that kernel at 0.560235 (margin 1.41e-7). New here: pair-type thinning by child states, single-majority thinning, record-dependent minority retention, and certification by exact invariant cones built by nested outer iteration. Machine-checked: all finite inequalities. Written, following van den Berg-Ermakov, Xu and Left-to-Solve: the factorization on the discovery tree, the missing-neighbour and order lemmas, the cone induction and the global coupling (submission/PROOF.md). Russo's and Strassen's theorems are cited, not reproved. Rebuilding from tools/p5612.json reproduces the certificate byte for byte; a brute-force simulation on the real lattice found all 1,698 sampled expansions inside the certified intervals. An independent adversarial AI referee found no gap. No human mathematician has reviewed the argument. The tracker has no other Problem 18 solution issue as of 2026-12-11.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
