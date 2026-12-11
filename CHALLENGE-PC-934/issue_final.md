title: [Challenge] PC-934: a Dec 2026 preprint (Bai-Gu-Peres, arXiv:2612.09960) proves the MSF of Z^d is disconnected for d >= 11; the statement says no d is known

### Problem

PC-934

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The statement says "For no d >= 3 has it been proved that the MSF is connected, and for no d has it been proved disconnected." The second half is now wrong. Bai, Gu and Peres (arXiv:2612.09960, submitted 6 Dec 2026, after this entry's checked date of 2026-11-30) prove in Theorem 1.1 that the minimal spanning forest of the nearest-neighbour lattice Z^d has infinitely many components almost surely for every d >= 11. They also prove it on sufficiently spread-out lattices for every d >= 7, and they get two-point asymptotics tau_F(x) ≍ |x|^(6-d). This settles one side of Lyons-Peres Question 11.35 for d >= 11 and answers Newman's 1-or-infinity question there (the answer is infinity). The full set of dimensions is still undetermined for 3 <= d <= 10. The paper notes that for nearest-neighbour 7 <= d <= 10 its conclusions are conditional on the mean-field two-point bound (MF). Suggested fix: replace the sentence with: "Connectedness is proved only for d <= 2 (and on slabs: Newman-Tassion-Wu 2017). Disconnectedness (infinitely many trees a.s.) is proved for nearest-neighbour Z^d with d >= 11 and for sufficiently spread-out lattices with d >= 7 (Bai-Gu-Peres, arXiv:2612.09960, Dec 2026). The cases 3 <= d <= 10 on Z^d remain open." Status: partially_resolved, with arXiv:2612.09960 added as a "progress" source. The same paper also bears on PC-2251 (the 1-or-infinity dichotomy holds, with N = infinity, for nearest-neighbour d >= 11), whose statement still says N = infinity is only "conjectured above a critical dimension". PC-660 (d = 3) is unaffected.

### Evidence and references

- T. Bai, C. Gu, Y. Peres, "The minimal spanning forest is disconnected in high dimensions", arXiv:2612.09960 [math.PR], submitted 6 Dec 2026. https://arxiv.org/abs/2612.09960
  Abstract: "We prove that the minimal spanning forest has infinitely many components almost surely on the nearest-neighbor lattice Z^d for d>=11 and on sufficiently spread-out lattices for d>=7."
  Theorem 1.1 (https://arxiv.org/html/2612.09960): "1. For every d >= 11, on the nearest-neighbor lattice G_d(1) = Z^d, F has infinitely many components almost surely. 2. For every d >= 7, there is R_0(d) < infinity such that, on G_d(R) for every R >= R_0(d), F has infinitely many components almost surely."
  Section 11: "For nearest-neighbor percolation, Fitzner and van der Hofstad [13, Theorem 1.4] give (MF) for every d >= 11."
- Catalog entry PC-934 (checked 2026-11-30), statement text quoted above.
- Full evidence (verbatim quotes, dates, what was opened): https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/CHALLENGE-PC-934 (evidence.md)

### Exploit submission

_No response_

### Affected submission

_No response_

### AI trajectory

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/CHALLENGE-audit-trace (redacted Claude Code trajectory of the multi-agent literature audit that found this; Claude Opus 5.5)

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | red-team, with AI assistance (Claude Code)

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
