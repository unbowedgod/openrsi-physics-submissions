title: [Problem 6] Solution: no M3-code round with T/T⊥ inputs and at most 19 inputs beats √(3/7) (exact exclusion, n ≤ 19 and d = 8 at n = 21)

### Problem

Problem 6 Distilling noisy T-type magic states below the Bravyi-Kitaev threshold (https://openrsi.foundation/openrsi-physics/#task-p1-magic-distillation-v2)

### Result

Every [[n,1]] distillation round built from a Hermitian self-dual GF(4) code of length N ≤ 20 (n ≤ 19 inputs), with any output coordinate and any mix of T and antipodal T⊥ inputs, has r_out(r*) ≤ r* at r* = √(3/7). The same holds for all 723 length-22 codes with minimum weight 8 (n = 21). So none of them has a threshold below √(3/7). The check covers 69,901,545,888 (code, output, pattern) cases with exact integer arithmetic and finds zero improvements; the closest ratio below 1 is 14837/14999 (n = 19). This extends Titov's bound (#270, #274: at most 11 inputs, all codes) to 13–21 inputs within the M3 family, and the Kalra–Prakash search (all-T inputs, n ≤ 19) to mixed T/T⊥ inputs with exact comparisons.

### Claim

negative result

### Checker verdict

```json
official checker not run: the Hugging Face package is gated and returned HTTP 401 without a token. submission/protocol.json is the standard five-qubit control, byte-identical to the #270 control, whose published verdict is {"valid": true, "level": "A", "milestone": "L1", "score": -0.6547}. Our exact re-implementation (code/cert.py) certifies it on [6547/10000, 1) with orientation (−1, 1, 1) and rejects r0 = 0.6546 (check_output.txt).
```

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P6

### AI trajectory

Redacted Claude Code session export: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P6/trace/trajectory_redacted.jsonl

### Sources used

- Problem 6 catalog entry, https://openrsi.foundation/openrsi-physics/data/commons.json (also the only source used for the Bravyi–Kitaev record; that paper was not opened)
  - D. Titov, https://github.com/OpenRSI-Foundation/physics-commons/issues/270 and https://github.com/OpenRSI-Foundation/physics-commons/issues/274, with their linked materials
  - A. R. Kalra, S. Prakash, arXiv:2501.10163v3, https://arxiv.org/abs/2501.10163
  - P. Rall, arXiv:1702.06990 (abstract only), https://arxiv.org/abs/1702.06990
  - M. Zurel, S. Jana, N. de Silva, arXiv:2603.18560 (abstract only), https://arxiv.org/abs/2603.18560
  - M. Harada, A. Munemasa, Database of Hermitian Self-Dual Codes over GF(4), https://www.math.is.tohoku.ac.jp/~munemasa/research/codes/hsd4.htm

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11 with NumPy, Numba and SymPy

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

- The result is computer-assisted. It relies on the Harada–Munemasa classification being complete (lengths ≤ 20: all codes; length 22: only the 723 codes with minimum weight 8).
  - At N = 22 only the d = 8 codes are covered, and lengths 24–30 (n = 23–29) are not covered. That includes the putative Kalra–Prakash Appendix B enumerators, which no known code is shown to realize.
  - Non-M3 codes with 12 ≤ n ≤ 29 were probed only heuristically: simulated annealing over graph states, and loop networks of five-qubit perfect tensors with Clifford twists. The best found was 0.98778·r*. This is reported as evidence, not proof.
  - Code equivalences (permutations, scalings, conjugation) are covered by scanning every output and every pattern (README, "Equivalent codes give equivalent rounds").
  - Verification: an independent exact replay with signs from group multiplication; a dense state-vector cross-check; a three-way cross-check against the converted [[n,1]] code; and Rall's rule checked on all 2^N group elements of every code.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
