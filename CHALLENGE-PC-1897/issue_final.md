title: [Challenge] PC-1897: Same Poletaev-Oganov paper listed twice with conflicting roles; NEO-DFT paper mis-tagged

### Problem

PC-1897

### Challenge type

Other

### Description

Sources list arXiv:2512.24849 as "progress" and doi:10.1038/s41524-026-02333-1 ("SSCHA-based evolutionary crystal structure prediction at finite temperatures with account for quantum nuclear motion") as "restated as open". These are the same work (identical title; the arXiv record is Poletaev & Oganov). That paper is the direct progress the problem asks for: it integrates machine-learned potentials with SSCHA "to enable evolutionary CSP on the quantum anharmonic free-energy landscape", but tests only LaH10, so the open part is transfer across compositions and pressures. The third source, arXiv:2603.06906 (NEO-DFT for hydrides and ice), is tagged "restated as open" but is a method for nuclear quantum effects benchmarked against SSCHA, not a structure search and not a restatement.
Requested fix: list the Poletaev-Oganov paper once as "progress" with its scope (LaH10 only) in the record line; re-tag 2603.06906 as related/progress.

### Evidence and references

(quotes in evidence.md; catalog snapshot of 2026-12-10, entry status "partially_resolved", checked 2026-11-30)
  - Poletaev & Oganov (arXiv 2025-12-31): https://arxiv.org/abs/2512.24849
  - Smith et al., Capturing nuclear quantum effects in high-pressure superconducting hydrides and ice with nuclear-electronic orbital theory (arXiv 2026-03-06): https://arxiv.org/abs/2603.06906
- Full evidence (verbatim quotes, dates, what was opened): https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/CHALLENGE-PC-1897 (evidence.md)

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
