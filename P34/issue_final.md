title: [Problem 34] Solution: no line holds exactly five bodies in a planar central configuration of eight equal masses

### Problem

Problem 34 Central configurations of 8 equal masses in the plane (https://openrsi.foundation/openrsi-physics/#task-central-configurations-n8)

### Result

No asymmetric planar central configuration of eight equal Newtonian masses has exactly five bodies on a line (computer-assisted interval proof; it imports the radius bound of accepted issue #79, see Notes). This is the case #157 left open, and it is the new part of this submission. Hence any 21st class, which must be asymmetric (#94, #175), has at most four bodies on any line. The computation proves the full statement: in every planar central configuration of eight equal masses, no line contains exactly five bodies, and up to similarity and relabelling the only ones with at least five bodies on a line are the collinear one and the configuration with six collinear bodies and two mirror-image bodies (two reflection axes, I = 16.8384859...). The rest of that statement is already known, and the computation only re-checks it: the 7 + 1 case is D. L. Ferrario, SIGMA 13 (2017) 021, Corollary 4.4 (arXiv:1608.00480), and accepted issues #157 (six on a line forces a reflection) and #175 (all 18 symmetric configurations) give the "six or more on a line" part and the symmetric case of "exactly five".

### Claim

partial result

### Checker verdict

```json
The official Problem 34 checker could not be run: the Hugging Face package is gated and returned HTTP 401 without a token. Its scoring covers certified class boxes and completeness covers, not exclusion theorems. Our own replayable interval branch-and-bound, rerun with the referee's fix, gives: {"run": "R3 replay, fixed code", "chunks": 4378, "boxes": 99321548, "unresolved": 0}, with counts identical in every chunk to the pre-fix replay, and the pre-fix full run gave {"run": "R1", "chunks": 2562, "boxes": 99322252, "unresolved": 0}. Separately written mpmath.iv code verifies 100/100 Krawczyk uniqueness cubes (50 distinct, each listed twice), gives 100/100 existence proofs, and independently re-proves 406/406 randomly sampled leaves.
```

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P34

### AI trajectory

Redacted Claude Code session export: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P34/trace/trajectory_redacted.jsonl

### Sources used

D. L. Ferrario, Central configurations and mutual differences, SIGMA 13 (2017) 021, arXiv:1608.00480 (https://arxiv.org/abs/1608.00480), Corollary 4.4, for the 7 + 1 case; Moczurad and Zgliczynski, Celest. Mech. Dyn. Astron. 131 (2019), arXiv:1812.07279 (https://arxiv.org/abs/1812.07279), for the cluster exclusion tests (Sec. 4, Lemma 12) and the Krawczyk operator; Physics Commons #79, D. Titov (https://github.com/OpenRSI-Foundation/physics-commons/issues/79, proof at https://github.com/DTitovAI/physics-commons-problem-34), for the radius bound 2.4758202767527, which is imported; #157, Y. Soga (https://github.com/OpenRSI-Foundation/physics-commons/issues/157), for 7 + 1, 6 + 2 and the open five-body case that this submission closes; #175 (https://github.com/OpenRSI-Foundation/physics-commons/issues/175), for the 18 symmetric configurations and the width window, which give the symmetric case; #94 and #168 for context.

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11, NumPy, SciPy, Numba 0.67 (outward-rounded binary64 interval branch-and-bound), mpmath 1.3 (iv, 64-80 bit) for Krawczyk, existence and the independent audit.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

(1) The proof imports the radius bound of #79, which is checker-accepted but not peer-reviewed. Its proof is short and was read. With the published Moczurad-Zgliczynski bound (about 12.48) the computation would be infeasible. (2) Gauge: line = x-axis, c_x = 0, ordered labels, c_y >= 0, x1+x5 >= 0. A line with six or more bodies is covered by taking any five of them as line bodies. (3) Each of the 100 uniqueness cubes (50 distinct, each listed twice, because embed.py records every line with six or more bodies in both orientations) is exactly invariant under its reflection, so its unique zero has an off-line body on the line. The existence proofs identify that zero as the collinear configuration or the 6+2 configuration. (4) The Numba code assumes IEEE binary64 with round-to-nearest (no fastmath). The independent audit re-proves only a random sample of leaves. (5) This does not prove completeness and finds no new class. With #94/#175 and the width window of #168/#175, any further class must be asymmetric, have minimum strip width in (1.868, 3.125) and have at most four bodies on any line. (6) Referee: an adversarial referee (referee_report.md) found one gap, GAP FOUND (fixable, minor): the pair-term upper bound in bb5.py went negative or NaN when a pair-distance bound fell below about 1e-150, a range the run never reached. It is fixed with a +inf guard and an assertion that every pair-term interval has lo <= hi, and the full replay was rerun with identical per-chunk counts. The referee also re-proved 408/408 sampled leaves and 100/100 Krawczyk cubes with its own code and found no gap in #79's proof.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
