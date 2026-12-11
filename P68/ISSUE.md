TITLE: [Challenge] Problem 68: statement does not fix the output pairing; with fixed pairing, 1/16 is excluded by the Problem 97 bound (D42)

### Problem

Problem 68

### Challenge type

Statement is ambiguous or differs from its source

### Description

Problem 68 (frontier-ghz6-heralded) asks for a heralded dual-rail three-qubit GHZ state from six single photons with total probability at least 1/16, using a static passive interferometer with at most 18 modes, photon-number-resolving detection and herald-dependent local corrections. The public statement (catalog and dataset card) does not say whether the three dual-rail output pairs are fixed in advance or may depend on the herald. This matters:

- With fixed pairs, the model is the n = 3 case of Problem 97 (any number of vacuum modes, n fixed dual-rail output pairs, herald-dependent local corrections). The Problem 97 dataset card reports that the comparator accepted the n = 3 bound P <= 1/32, and lists D42, a Lean proof that 2/4^n is optimal for every n >= 2. Then every circuit allowed by Problem 68 has yield at most 1/32 < 1/16, the 1/16 target cannot be reached, and the catalog status "open" is inconsistent with D42. The Problem 68 dataset card itself says its agent run argued that 1/16 is impossible for fixed pairing (maximum 1/32, attained from 12 modes).
- With herald-dependent re-pairing the Problem 97 bound does not apply. The Problem 97 text notes that re-pairing lifts the two-qubit Bell value from 1/8 to 3/16, so the question would be genuinely open there.

Suggested fix: state in Problem 68 whether the output pairing is fixed. If fixed, mark the problem as settled negatively by the Problem 97 n = 3 bound (D42) and cite it; if herald-dependent pairing is allowed, say so explicitly. As a consistency check, we also give an exactly verified 12-mode circuit with total probability 1/32 (a dual-rail version of the Chin-Karczewski-Kim scheme). This is not a new theorem and not a new bound: we did not re-prove D42 (Problem 97's Lean files are gated) and we could not read Problem 68's gated task.md and check.py. This issue is complementary to #477, which analyses unequal wave packets for the same task and states 1/32 optimality conditionally on the Problem 97 bound.

### Evidence and references

- Catalog entries 68 and 97 (commons.json) and tasks.json: https://openrsi.foundation/openrsi-physics/data/commons.json
- Problem 68 dataset card, opened 2026-12-11: https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ghz6-heralded
- Problem 97 dataset card (n = 3 bound P <= 1/32, D42, the re-pairing remark), opened 2026-12-11: https://huggingface.co/datasets/OpenPhysics-Bench/frontier-lo-ghzn-generation
- S. Chin, M. Karczewski, Y.-S. Kim, arXiv:2310.10291 (Quantum 8, 1572, 2024), Appendix B, translated to dual rail in 12 modes.
- Exact check (SymPy over Q(sqrt 2), no permanents), run again on 2026-12-11: 433 nonzero heralds, 8 successful heralds of probability 1/256 each, each giving (|000> +- |111>)/sqrt 2, exact total 1/32. An independent float analyser with permanents agrees; an n = 2 sanity check reproduces 1/8 (fixed pairing) and 3/16 (herald-dependent pairing).
- Reproduction code, circuit and logs: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P68 (`python submission/verify_exact.py submission/circuit.json`, about 30 s).
- Related tracker issue: https://github.com/OpenRSI-Foundation/physics-commons/issues/477

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P68/trace

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | red-team, with AI assistance (Claude Code)

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
