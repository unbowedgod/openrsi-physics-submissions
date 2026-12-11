title: [PC-90018] Solution: certified bound beta_c > 1589/2500, i.e. t_c < 2500/1589 = 1.57332, for the inverse-square Ising chain

### Problem

PC-90018 Critical temperature of the one-dimensional inverse-square Ising chain (https://openrsi.foundation/openrsi-physics/#commons/p/PC-90018)

### Result

Computer-assisted proof that the chain is disordered at K = 1589/2500 = 0.6356, so t_c < 2500/1589 = 1.573317. With the order-side bound of Douglas-Mghirbi, posted (Zenodo preprint 24665146 v2.0.0), the certified bracket is 7225/11544 = 0.62587 < t_c < 1.57332. This improves their certified upper bound t_c < 1000/631 = 1.584786 (same preprint, Theorem B.1) by 0.0115 (an intermediate unposted run gave 1000/632). A second certificate (different R and tail fit, same method and code) gives t_c < 1000/635 = 1.574803.

### Claim

partial result

### Checker verdict

```json
no checking program for this problem (expert). For each certificate, cert2.py, a second implementation (independent arithmetic and code), and a clean replay print "success": true (check_output.txt).
```

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-90018-v2

### AI trajectory

Redacted Claude Code session export: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-90018-v2/trace/trajectory_redacted.jsonl

### Sources used

Douglas & Mghirbi, "Which critical temperatures are computable?", v2.0.0, https://zenodo.org/records/24665146 and https://github.com/Apsiape/critical-temperatures (proof chain of Appendix B.2; our engine generalizes their lower_two_tail_certificate.py); Tower et al., Phys. Rev. E 114, 044128 (2026) (numerical comparison only). Related work: physics-commons issue #174 (the proposal that became PC-90018) lists Monroe 1994 (t_c <= 1/0.61128 = 1.6359, weaker) but does not cite Douglas & Mghirbi; the current rigorous record is Douglas & Mghirbi, t_c < 1000/631 = 1.584786, posted (Zenodo preprint 24665146 v2.0.0).

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11, numpy, scipy, numba (trial vectors only), Python fractions/decimal for the exact steps.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

Claim detail: improvement of the best rigorous upper bound on t_c (Douglas-Mghirbi, Zenodo preprint 24665146 v2.0.0). The width-0.006 target is not reached, and the lower bound is unchanged at 0.62587. An independent adversarial referee reviewed the v2 claim (referee_report.md): verdict SOUND.

Method = Douglas-Mghirbi Proposition B.7 (GHS comparison + transfer operator + Collatz bounds + 2 beta m^2 >= 1 jump) with five LP-fitted exponential tails at exact range R = 5 (missing coupling mass 0.00187, versus 0.00985 in the paper and 0.00448 in our v1; 27.0M-state truncated transfer matrix). A float survey shows the threshold depends on both R and the missing mass, and that extra tails beat extra exact distances. The k-tail versions of their Lemmas B.5/B.6 are stated in README.md. Implementation 1 bounds rounding a priori for nonnegative sums; Implementation 2 rounds outward after every operation. The imported theorems (jump inequality, GHS) are used as stated by Douglas-Mghirbi; we did not reopen the original papers. The order side (t_c > 0.626) is unchanged; README.md explains why its route cannot go below beta ~ 0.889 and why the cheapest tightening moves it by only ~0.0002.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
