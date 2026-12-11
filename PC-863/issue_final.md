title: [PC-863] Solution: the (2,2,4,4) local Bell polytope has exactly 34 facet classes (11,665,992 facets), now proved complete

### Problem

PC-863 Complete facet descriptions of local Bell correlation polytopes (https://openrsi.foundation/openrsi-physics/#commons/p/PC-863)

### Result

For two parties with two settings and four outcomes each, the local polytope (256 vertices, dimension 48) has exactly 34 facet classes under relabelling of parties, settings and outcomes, for a total of 11,665,992 facets. Jesus and Zambrini Cruzeiro (2023) called this list "possibly complete" without proof; we certify that it is complete.

### Claim

partial result

### Checker verdict

```json
The problem's verifier (HF physics-commons-tasks/PC-000863/tests/verifier) is gated and could not be run. Our replay verdict: {"problem": "PC-863", "scenario": "(X,Y,A,B)=(2,2,4,4)", "facet_classes": 34, "facets": 11665992, "reps_ok": true, "closure": {"classes_checked": 33, "unknown_neighbours": 0, "methods": ["cdd", "panda"]}, "ns_vertex_classes": 4, "ns_nonlocal_classes_with_known_witness": true, "complete": true, "seconds": 6470}
```

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-863

### AI trajectory

Redacted Claude Code session export: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-863/trace/trajectory_redacted.jsonl

### Sources used

- J. Jesus, E. Zambrini Cruzeiro, Tight Bell inequalities from polytope slices, PRA 108, 052220 (2023), https://arxiv.org/abs/2212.03212
- C. Staufenbiel, Bell Inequalities from Polyhedral Sampling (2026), https://arxiv.org/abs/2604.22859
- E. Zambrini Cruzeiro, N. Gisin, How many settings can a tight Bell inequality require? (2026), https://arxiv.org/abs/2611.37893
- J. Barrett et al., Non-local correlations as an information theoretic resource, PRA 71, 022101 (2005), https://arxiv.org/abs/quant-ph/0404097 (Theorem 1, cross-check only)
- PANDA (Lörwald and Reinelt), https://comopt.ifi.uni-heidelberg.de/software/PANDA/

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; PANDA 2016-03-07; pycddlib (cddlib, GMP exact arithmetic); Normaliz 3.11.1; Python/numpy; lrslib (attempted cross-check only)

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

Claim detail: a solved instance in the sense of the problem statement, which counts "a certified complete facet-class list for a scenario where none is known" and gives two parties with two four-outcome settings each, (2,2,4,4), as its first example. The general problem stays open.

- Proof structure:
  (1) Symmetric adjacency decomposition: every neighbour of each of the 33 non-positivity classes lies in the 34 classes. Ridges were computed with exact cdd, or with PANDA sub-runs using stabiliser maps.
  (2) NS(2,2,4,4) has exactly 4 vertex classes (deterministic, and 1/2-, 1/3- and 1/4-boxes), computed by vertex adjacency decomposition and in agreement with Barrett et al. Every nonlocal NS vertex violates a facet in a known class.
  (3) Lemma: the facets visible from an NS point form a connected subgraph of the facet graph (an upper level set on the polar) and contain no positivity facet. Every non-positivity facet is visible from some NS vertex.
  Together these give completeness without ever computing the adjacency of the positivity facet, whose 240-vertex facet is where PANDA's Fourier-Motzkin step stalls.
- Independent checks:
  - The representatives were re-verified with a separate group-enumeration canonical form.
  - The 26 classes with at most 112 tight vertices were re-checked with cdd instead of PANDA.
  - The 7 largest classes (128-160 tight vertices) were re-checked with PANDA, using different generators and --integer-type=safe. All 33 non-positivity classes are also confirmed by an exact second engine, Normaliz 3.11.1, with exact ridge and ridge-orbit counts identical to the cdd and PANDA runs, identical neighbour-class sets and 0 unknown neighbours. Classes 0-29 are also confirmed by cdd. The cdd runs for classes 30-32 did not finish in 3.3 h.
  - The lemma is a written argument (README) and is not formalised.
- Match with published lists: our classes split by lifting type exactly as in Jesus and Zambrini Cruzeiro's appendix tables (10 lifted CHSH, 7 lifted I2233, 4 [[3,4],[3,4]], 2 [[3,4],[4,4]], 10 non-lifted); their own inequality file is paywalled. All 34 inequalities of Staufenbiel's machine-readable list (https://github.com/christian512/panda, results/bell_full_probability/2244) are facets and map one to one onto our 34 classes. Our explicit representatives are in submission/reps_2244.json.
- Independent referee report: referee_report.md (verdict SOUND).

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
