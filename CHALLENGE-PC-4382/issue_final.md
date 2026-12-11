title: [Challenge] PC-4382: best-known-result line omits the published complete two-loop electroweak virtual corrections to e+e- -> HZ

### Problem

PC-4382

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The statement gives the state of the art as "The one-loop electroweak, mixed O(αα_s), and closed-fermion-loop two-loop electroweak contributions to ZH have been calculated", and asks solvers to "compute the remaining O(α²) electroweak correction to the ZH cross section, including the full two-loop contribution without closed fermion loops." This omits a published result. Chen, Guan, He, Li, Liu and Ma computed the complete two-loop electroweak corrections to e+e- -> HZ, bosonic diagrams included, as unrenormalized virtual amplitudes (arXiv:2209.14953, Phys. Rev. D 114, 013003 (2026)). Their paper calls this "the most difficult part of the complete NNLO EW corrections" and says real-emission corrections are still to come. The problem itself remains open: no renormalized, infrared-safe NNLO bosonic cross section has been published, and the 2026 ESPPU briefing (arXiv:2609.18607, the entry's own source) still names the missing NNLO EW corrections without closed fermion loops as the main uncertainty. The record line and the task should be updated, for example: "The complete two-loop virtual electroweak amplitudes, unrenormalized and including bosonic contributions, are known (Chen et al., PRD 114, 013003 (2026)). What remains is their renormalization, the matching real-emission (double-real and real-virtual) contributions, and an infrared-safe O(α²) cross section." The source list should add arXiv:2209.14953.

### Evidence and references

- X. Chen, X. Guan, C.-Q. He, Z. Li, X. Liu, Y.-Q. Ma, "Complete two-loop electroweak corrections to e+e- -> HZ", arXiv:2209.14953 (29 Sep 2022), published Phys. Rev. D 114, 013003 (2026). https://arxiv.org/abs/2209.14953 . Published abstract (INSPIRE): "We compute the complete two-loop unrenormalized electroweak corrections to the Higgsstrahlung process e+e- -> HZ at future Higgs factories." Conclusion of arXiv v1: "What we have done is the most difficult part of the complete NNLO EW corrections for H + Z production at the future Higgs factory. In the near future, we will calculate also real-emission corrections and then the complete NNLO EW corrections can be achieved."
- ESPPU 2026 Electroweak WG, arXiv:2609.18607 (Sep 2026): "For associated HZ production, the current error estimate is taken from Ref. [26], which is mainly driven by the missing NNLO electroweak corrections without closed fermion loops." This confirms the problem is still open, but the briefing does not cite 2209.14953.
- Closed-fermion-loop result already in the entry: Freitas, Song, Xie, arXiv:2305.16547, PRD 108, 053006 (2023).
- Full evidence (verbatim quotes, dates, what was opened): https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/CHALLENGE-PC-4382 (evidence.md)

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
