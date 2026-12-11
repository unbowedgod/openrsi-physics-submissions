title: [Challenge] PC-264: preprint arXiv:2611.37775 proves an NPT Werner state has zero distillable secret key; "disputed" status and sources out of date

### Problem

PC-264

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The entry is "disputed" and lists one resolution source: the OpenAI preprint (27 Sep 2026), which builds an entangled state on C^10 x C^10 with zero distillable key "for the local-instrument protocols specified here".

The entry (checked 2026-11-29) is missing an independent answer posted two days before that check date: Blakaj, K. Horodecki, Poszwa, Theurer, Winczewski, "NPT states with zero distillable secret key", arXiv:2611.37775 (27 Nov 2026). The preprint proves that the Werner state (23I - 3F)/1448 on C^8 x C^8 has zero distillable secret key. Its bound covers separable operations on any number of copies and private-state tests with shields of any finite size, including shields that grow with the number of copies. Separable operations contain the local operations with two-way public communication in the statement, so, if it holds up, this answers the question "no" with a standard key definition. It builds on Faisal, arXiv:2611.34921 (NPT bound entanglement exists for every local dimension d >= 3).

Suggested fix: add arXiv:2611.37775 (and arXiv:2611.34921 as background) as resolution sources. Then either move the status to "solved" (answer: no), or state precisely what remains disputed. Both papers are unrefereed preprints, and I did not check the proofs.

### Evidence and references

- https://arxiv.org/abs/2611.37775
  - https://arxiv.org/abs/2611.34921
  - https://raw.githubusercontent.com/openai/math/main/preprints/Entanglement-with-zero-distillable-secret-key-in-local-dimension-ten-September-27-2026/paper.pdf
- Full evidence (verbatim quotes, dates, what was opened): https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/CHALLENGE-PC-264 (evidence.md)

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
