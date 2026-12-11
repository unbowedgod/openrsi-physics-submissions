title: [Challenge] PC-470: Azadi & Drummond 2022 is the record result, mislabeled 'restated as open'; listed poser contradicted

### Problem

PC-470

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The entry is partially_resolved, but the source tagged "restated as open" (arXiv:2201.08743, Azadi & Drummond, 2022) is in fact the most recent thermodynamic-limit QMC answer to every sub-question in the statement: it finds a direct first-order transition from the paramagnetic fluid to a bcc Wigner crystal at r_s = 86.6(7), no region of stability for a ferromagnetic (spin-polarized) fluid, and a possible antiferromagnetic-to-ferromagnetic transition inside the crystal at r_s = 93(3) (so the crystal first forms with antiparallel spins). This directly contradicts the listed "posed" source cond-mat/9810126 (Ortiz, Harris, Ballone 1999), which reported a partially polarized fluid for 25 <= r_s <= 35 and freezing into a ferromagnetic crystal at r_s = 65 +/- 10. Also, arXiv:1601.03544 ("posed", 2016) and doi:10.1002/wcms.1257 ("survey", 2016) are the same Loos & Gill review listed twice.
Requested fix: re-tag 2201.08743 as the best-known/progress result and state its numbers in the record line; note the conflict with Ortiz et al. (status could be "disputed" or remain partially_resolved with the 2022 result as record, pending independent confirmation); drop the duplicate Loos-Gill entry or keep it once as survey.

### Evidence and references

(quotes in evidence.md; catalog snapshot of 2026-12-10, entry status "partially_resolved", checked 2026-11-29)
  - Azadi & Drummond, Low-density Phase Diagram of the Three-Dimensional Electron Gas (arXiv 2022-01-21): https://arxiv.org/abs/2201.08743
  - Ortiz, Harris, Ballone, Zero Temperature Phases of the Electron Gas (arXiv 1998-10-09; catalog 'posed'): https://arxiv.org/abs/cond-mat/9810126
  - Loos & Gill, The uniform electron gas (arXiv 2016-01-14) = catalog 'survey' doi:10.1002/wcms.1257: https://arxiv.org/abs/1601.03544
- Full evidence (verbatim quotes, dates, what was opened): https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/CHALLENGE-PC-470 (evidence.md)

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
