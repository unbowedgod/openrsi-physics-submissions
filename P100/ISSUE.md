TITLE: [Problem 100] Solution: No additive cyclic qutrit code with n <= 11 beats the Golay Strange-state threshold under any syndrome or origin (negative result, searched class only)

### Problem

Problem 100 Distilling the qutrit Strange state from noisier inputs (https://openrsi.foundation/openrsi-physics/#task-frontier-qutrit-strange-distill)

### Result

The target is not reached: no single-syndrome protocol searched exceeds the Golay threshold 0.387154 (2/5 not reached). The searched class is all additive (F3-linear) cyclic [[n,1]]_3 stabilizer codes, each under every syndrome and every logical Wigner origin. For n in {4,5,7,8,10,11}, exact rational certificates show that nothing exceeds 0.387, and for n = 11 only the standard Golay branch survives. For n = 13 at the zero origin (exact certificate), 276 of 900 codes distil with linear suppression, best threshold 0.29383270506832 (below Golay and below the 0.34394 of Zurel et al.); an all-origin float screen at n = 13 finds nothing at or above 0.30. For n = 14 only the zero origin was done (nothing distils).

### Claim

negative result

### Checker verdict

No official checker verdict: the Hugging Face task package is gated and no access token was available. Our own exact-certificate runs are in check_output.txt of the materials. `submission/best_n13_protocol.json` uses the {n, stabilizers, origin} format of #238; it would give a threshold of 0.2938 (below Golay).

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P100

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P100/trace

### Sources used

- Prakash, arXiv:2003.02717 (https://arxiv.org/abs/2003.02717)
- Prakash and Singhal, arXiv:2408.00436 (https://arxiv.org/abs/2408.00436)
- Zurel, Jana and de Silva, arXiv:2603.18560v2 (https://arxiv.org/abs/2603.18560)
- Wang, arXiv:2611.17823 (https://arxiv.org/abs/2611.17823)
- Titov, physics-commons issue #238 (https://github.com/OpenRSI-Foundation/physics-commons/issues/238) and its public materials
- OpenPhysics-Bench, OpenRSI Foundation (2026), public dataset card (https://huggingface.co/datasets/OpenPhysics-Bench/frontier-qutrit-strange-distill)

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3, NumPy, SciPy, SymPy (exact Fraction arithmetic for the certificates).

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

Scope: the result covers only the searched class (additive cyclic [[n,1]]_3 codes with gcd(n,3) = 1, n in {4,5,7,8,10,11,13,14}, single syndrome). It does not exclude non-cyclic codes, other lengths (n = 16 and lengths divisible by 3 were not run), or multi-syndrome protocols. Exact certificates: n <= 11 (all syndromes and origins) and n = 13 (zero origin). Floating-point screens only: n = 13 all origins. Not run: n = 14 all origins. Relation to #238 (Titov, accepted): #238 does not beat the Golay threshold; it recovers 88 single-site Golay syndromes with quadratic yield 23/1728 and excludes arbitrary two-site Clifford modifications of Golay from beating it. We work in a different class and do not cover its multi-syndrome protocol. Prakash and Singhal cover all [[n,1]] codes for n <= 9 at the trivial syndrome and transversal-Clifford CSS codes for odd n <= 23; Zurel et al. cover the QR codes over F9. The formalism matches #238 and Prakash-Singhal and reproduces Golay 0.38715434647179553 and the checker value 0.2042143970205837 quoted in #238. The n = 13 distillers were not found in the sources we read, which does not prove they are unreported; they are below the published 0.34394 and are not an improvement.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
