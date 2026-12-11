title: [PC-90003] Solution: Partial independent audit of Marshall v1.0.1; no gap found in the reduction, interval code, coverage or sampled sweep

### Problem

PC-90003 Is the double-lattice packing of regular heptagons globally densest? (https://openrsi.foundation/openrsi-physics/#commons/p/PC-90003)

### Result

I found no gap in Marshall's Zenodo v1.0.1 proof. This adds to the partial verification in #96:
- the global reduction (L1, L2, L3, L5), checked by hand, with a short proof of the passage to disc density, which the draft only asserts;
- every discard rule of the interval code, checked for direction and rigour, and every constant enclosure checked exactly;
- the released code against an independent interval evaluator of the written definitions, at 300 points;
- coverage of the canonical domain by the 99 sweep roots;
- 5,940 random admissible points across all 99 roots and an adversarial SLSQP search, all checked rigorously and all at or above tau (the search's minimum is the double lattice);
- from-scratch replays, on another machine, of main slice 30 and obtuse slices 27 and 28 (1.49 million boxes): every final counter is identical to the original logs.

### Claim

partial result

### Checker verdict

```json
no checking program for this problem
```

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-90003

### AI trajectory

Redacted Claude Code session export: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-90003/trace/trajectory_redacted.jsonl

### Sources used

- L. Marshall, Regular heptagon packings: the Kuperberg double-lattice density is an upper bound, Zenodo v1.0.1 (2026), https://doi.org/10.5281/zenodo.24451168
- PC-90003 problem proposal and prior partial verification, https://github.com/OpenRSI-Foundation/physics-commons/issues/96
- Physics Commons catalog entry, https://openrsi.foundation/openrsi-physics/data/commons_founding.json

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.13 with numpy 2.5.4, mpmath 1.4.1 (interval arithmetic), scipy 1.18.1 (SLSQP) and python-flint 0.9.0; the released bnb2.py, re-run unchanged for the replays.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

- PC-90003 asks for exactly this audit; this is a partial result toward it. It builds on the partial verification in #96 (D. Titov), whose replays cover main slices 6, 38 (from its root), 39g and 39h and obtuse slice 31; we did not redo those.
- This does not complete the audit. Apart from the 17 slices replayed in #96, by Marshall and here, the sweep roots (82 of 99) rest on a single cloud run each, and the code writes no per-box certificate.
- None of these issues breaks the proof. Formal-rigour points:
  - the D5 table bounds are float plus a 1e-12 pad (bnb2.py:291-328);
  - PI7, P7I and the Taylor coefficients contain their true values only through the 2^-51 widening.
- Write-up points:
  - the disc-density passage at PROOFS-DRAFT.md:286 is asserted rather than proved;
  - typo at PROOFS-DRAFT.md:368.
- Details are in submission/AUDIT-REPORT.md.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
