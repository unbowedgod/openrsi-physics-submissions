TITLE: [Problem 33] Solution: computer-assisted (Arb) KAM stability proof for the Moth I three-body orbit (partial: not checker-certified)

### Problem

Problem 33 Nonlinear stability of a three-body choreography (https://openrsi.foundation/openrsi-physics/#task-three-body-periodic-orbits-v2)

### Result

For equal masses at zero angular momentum and energy E = 3(vx^2 + vy^2) - 5/2 (Moth I, Hristov-Hristova-Tanikawa catalogue entry #2), the reduced 4D syzygy return map has a fixed point within 1.3e-29 of (2, 1, -vx, 2vx), unique in a 16-segment multiple-shooting box; it is a periodic orbit with word 2132123123123213 and T in 14.894305175042123723 +/- 3.4e-19. At it the map has two distinct elliptic pairs (mu1 = -1.9973984152796 +/- 6e-14, mu2 = 1.0821057672426 +/- 4e-14), rotation numbers nu = (0.4918813053660, 0.15901293890376), nonresonance to order 4 (margin 0.014842), and nonzero twist det Im(d) = -423828.8 +/- 0.035. By the Kapela-Simo criterion Moth I is KAM stable.

### Claim

partial result

### Checker verdict

No official verdict. The official task package (task.md, CAPD checker, schema) is gated on Hugging Face (HTTP 401) and could not be run; the site's note says the published fixed-step verifier fails on Moth I (interval division by zero). Our own Arb ball-arithmetic verifier (`python -I prove.py 192`) reports the KAM criterion satisfied, and a clean replay with different integration parameters (Krawczyk 5.6e-42, det -423828.8 +/- 0.040) agrees. The submission is our verifier plus its data, not input for the official checker.

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P33

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P33/trace

### Sources used

- Task data: https://openrsi.foundation/openrsi-physics/data/commons.json , https://openrsi.foundation/openrsi-physics/data/tasks.json , https://openrsi.foundation/openrsi-physics/data/site.json , https://openrsi.foundation/openrsi-physics/join.txt
- Setup review (U. Singh): https://github.com/OpenRSI-Foundation/openphysics-bench/blob/main/reviews/three-body-periodic-orbits-v2/three-body-periodic-orbits-v2-setup-1.pdf
- T. Kapela, C. Simo, Rigorous KAM results around arbitrary periodic orbits for Hamiltonian systems, Nonlinearity 30, 965 (2017): https://arxiv.org/abs/1105.3235
- I. Hristov, R. Hristova, K. Tanikawa, https://arxiv.org/abs/2510.22802 ; data site https://db2.fmi.uni-sofia.bg/3bodystab971/
- V. Dmitrasinovic et al., https://arxiv.org/abs/1705.03728 ; M. Suvakov, V. Dmitrasinovic, https://arxiv.org/abs/1303.0181

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11 with python-flint 0.9.0 (Arb ball arithmetic) for the rigorous part; NumPy 2.4 and SciPy 1.17 (DOP853) for the non-rigorous red-team check only.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

Only the KAM (twist) step is claimed as new. Existence and linear stability of Moth I are not claimed as new: a forum post we could not open may claim a computer-assisted proof of them, and the orbit's linear stability is listed in the cited literature. The result is mathematically a full KAM proof for an orbit whose root differs from 123, which meets the task's L3 criterion, but it is not checker-certified. The label k = 3, tau = T/2 assumes the R3 reversing symmetry, which this symmetry-free proof does not certify (orbit.json gives it as a numerical description). Moth I is not a choreography; the L4 target (a KAM-stable choreography) is not addressed. The criterion used is the task's (two distinct elliptic pairs, nonresonance to order 4, nonzero twist determinant); it is sufficient, not necessary. The minimum pairwise distance (about 0.0795) is a numerical value, not certified. Checks: independent float re-derivation (normalised twist agrees), tail stress tests, and an adversarial AI referee who found the proof SOUND (referee_report.md). One known code gap: the tail bound has no explicit r < 1 guard, which is not triggered here. No human expert has reviewed the proof. No other Problem 33 solution or status issue was found on the tracker as of 2026-12-11.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
