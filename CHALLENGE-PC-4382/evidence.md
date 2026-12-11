# Evidence for the PC-4382 challenge

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/578

Catalog entry (commons_founding.json, fetched 2026-12-10). PC-4382, status open, checked 2026-12-01. Statement excerpt:
> "compute the remaining O(α²) electroweak correction to the ZH cross section, including the full two-loop contribution without closed fermion loops. The one-loop electroweak, mixed O(αα_s), and closed-fermion-loop two-loop electroweak contributions to ZH have been calculated."

Sources listed in the entry: arXiv:2305.16547 (posed) and arXiv:2609.18607 (restated as open). arXiv:2209.14953 is not listed.

## 1. Chen et al., arXiv:2209.14953 (opened: arXiv PDF v1 and the INSPIRE record)
- URL: https://arxiv.org/abs/2209.14953. Preprint 2022-09-29. INSPIRE publication info: Phys. Rev. D 114, 013003 (2026).
- INSPIRE abstract (published title "Complete two-loop unrenormalized electroweak corrections to e+e- -> HZ"):
  > "We compute the complete two-loop unrenormalized electroweak corrections to the Higgsstrahlung process e+e- -> HZ at future Higgs factories. ... We find that the finite part of the unrenormalized two-loop electroweak corrections can contribute a few thousandths ... This work represents the first complete calculation of the unrenormalized two-loop electroweak corrections for processes with four external particles."
- arXiv v1 introduction: "Recently some integrals involved in two-loop EW corrections were calculated [19, 20], but complete two-loop calculation is still missing." and "25377 Feynman diagrams".
- arXiv v1 summary:
  > "What we have done is the most difficult part of the complete NNLO EW corrections for H + Z production at the future Higgs factory. In the near future, we will calculate also real-emission corrections and then the complete NNLO EW corrections can be achieved."
- The paper also says divergences "should be canceled if we sum over all contributions at NNLO level, including real emissions", so the result is not yet an IR-safe cross section.

## 2. ESPPU EW briefing, arXiv:2609.18607 (opened: arXiv PDF)
> "For associated HZ production, the current error estimate is taken from Ref. [26], which is mainly driven by the missing NNLO electroweak corrections without closed fermion loops."
Ref. [26] is Freitas, Song, Xie, arXiv:2305.16547. The briefing does not cite 2209.14953.

## 3. Citation check (INSPIRE, refersto:recid:2158434, 24 citing records as of 2026-12-10)
No citing paper presents a renormalized, IR-safe complete NNLO EW e+e- -> ZH cross section. The 2025 Price-Krauss paper (arXiv:2512.04959, PRD 113, 073008 (2026)) builds an automated NNLO_EW lepton-collider generator framework, not this result.

## Conclusion
The problem is still open, but its best-known-result line is incomplete: the full two-loop virtual EW amplitude, including the bosonic part, has been published. The challenge asks the entry to cite it and to narrow the task to renormalization, real emission and an IR-safe cross section. This is a minor record-line correction, not a solution.
