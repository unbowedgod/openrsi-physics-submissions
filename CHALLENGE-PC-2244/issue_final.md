title: [Challenge] PC-2244: status "disputed" but we found no conflicting published claim; Cai states the n >= 4 formula as Theorem 1.4

### Problem

PC-2244

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The entry is marked "disputed" (published claims disagree) and calls ξ_j = ((j + β_j)^2 − 1)/12 "Cai's proposed formula". The cited source does not present it as a proposal. In arXiv:2611.05101 (v2, 19 Nov 2026) the formula is stated as Theorem 1.4 ("Higher monochromatic arm exponents"): for each n >= 4 there is a unique β_n in (0,1) with spectral radius r(L_{n,β_n}) = 1 and ξ_n = ((n + β_n)^2 − 1)/12. The proof is sketched in a supplementary note (Sections 4-5), and the paper says AI tools were used for calculations, technical estimates and functional-analysis proofs, especially for n >= 4. We found no published claim that disagrees. The paper reports that its numerical values ξ_4 ≈ 1.35, ξ_5 ≈ 2.10 and ξ_6 ≈ 3.0 are consistent with the earlier transfer-matrix estimates (Jacobsen-Zinn-Justin 2002). Its exact ξ_3 ≈ 0.76928375 agrees with an independent 2026 numerical estimate, 0.7692(3). What is open is whether a complete, checked proof exists for n >= 4, not a conflict between published claims. Suggested fix: change the status from "disputed" to "partially_resolved". Describe the result as "a characterization stated as a theorem (Cai 2026, Thm 1.4) with the n >= 4 proof only sketched", not as a "proposed formula". Reword the task as "give a complete proof of Theorem 1.4 of arXiv:2611.05101 for n >= 4, or find an error in it, and compute β_j / ξ_j to certified precision". If the maintainers had a specific dissenting source in mind, the entry should cite it.

### Evidence and references

- G. Cai, "Monochromatic arm exponents for critical planar percolation", arXiv:2611.05101 [math.PR], v1 3 Nov 2026, v2 19 Nov 2026. https://arxiv.org/abs/2611.05101 (full text https://arxiv.org/html/2611.05101)
  Abstract: "Our approach also gives an explicit spectral characterization of monochromatic n-arm exponents for all n≥4."
  Theorem 1.4: "(Higher monochromatic arm exponents). For each n ≥ 4 and 0 < β < 1, let ℒ_{n,β} be the positive operator on L^1(Δ_{n−1}, dx) defined in [Cai26, (1.1)]. There is a unique β_n ∈ (0,1) such that r(ℒ_{n,β_n}) = 1, ξ_n = ((n+β_n)^2 − 1)/12."
  After Theorem 1.4: "In [Cai26], we explicitly define the operator ℒ_{n,β} and sketch how the proof for ξ_3 extends to ξ_n with n ≥ 4." ... "Numerical values for ξ_n ≈ 1.35 ≈ 2.10 ≈ 3.0 ≈ 4.1 [n = 4..7] For n = 4, 5, 6, these values are consistent with the transfer-matrix estimates in [JZJ02]."
  On ξ_3: "In a recent independent numerical study [WDL26], the authors obtained the estimate ξ_3 = 0.7692(3) ... Their numerical result is in excellent agreement with our exact formula for ξ_3."
  AI statement: "AI tools were used in carrying out calculations, technical estimates, and proofs in functional analysis, especially for n ≥ 4."
- Catalog entry PC-2244 (status "disputed", checked 2026-11-30).
- Full evidence (verbatim quotes, dates, what was opened): https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/CHALLENGE-PC-2244 (evidence.md)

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
