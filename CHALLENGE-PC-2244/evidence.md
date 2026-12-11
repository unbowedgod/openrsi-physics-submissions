# Evidence for PC-2244 challenge

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/573

Verified 2026-12-10 by opening https://arxiv.org/abs/2611.05101 (submission history: v1 Tue 3 Nov 2026, v2 Thu 19 Nov 2026; comments: "41 pages, 5 figures. Added a reference to recent numerical results by Wang, Deng, and Li") and the full text https://arxiv.org/html/2611.05101.

Verbatim passages (math flattened from the HTML):
1. Abstract: "We determine the monochromatic three-arm exponent for critical planar percolation through the exact spectral threshold of an explicit positive integral operator family with elementary kernels, obtaining ξ_3=0.76928375⋯ ... Our approach also gives an explicit spectral characterization of monochromatic n-arm exponents for all n≥4."
2. "Theorem 1.4 (Higher monochromatic arm exponents). For each n ≥ 4 and 0 < β < 1, let ℒ_{n,β} be the positive operator on L^1(Δ_{n−1}, dx) defined in [Cai26, (1.1)]. There is a unique β_n ∈ (0,1) such that r(ℒ_{n,β_n}) = 1, ξ_n = ((n+β_n)^2 − 1)/12. (1.7) The spectral radius is less than one for 0 < β < β_n and greater than one for β_n < β < 1. At β = β_n, the eigenvalue one is algebraically simple."
3. "In [Cai26], we explicitly define the operator ℒ_{n,β} and sketch how the proof for ξ_3 extends to ξ_n with n ≥ 4." / "This is sketched in [Cai26, Sections 4 and 5]."
4. "Finite-dimensional approximations of ℒ_{n,β} give the following numerical evaluations for ξ_n: n 4 5 6 7 / ≈ 1.35 ≈ 2.10 ≈ 3.0 ≈ 4.1. For n = 4, 5, 6, these values are consistent with the transfer-matrix estimates in [JZJ02]."
5. "In a recent independent numerical study [WDL26], the authors obtained the estimate ξ_3 = 0.7692(3) from the fractal dimension of triconnected clusters in critical site percolation on the triangular lattice. Their numerical result is in excellent agreement with our exact formula for ξ_3."
6. AI statement: "Within this framework, AI tools were used in carrying out calculations, technical estimates, and proofs in functional analysis, especially for n ≥ 4."

Catalog text challenged (PC-2244, status "disputed", checked 2026-11-30): "In particular, establish or correct Cai's proposed formula ξ_j = ((j + β_j)^2 − 1)/12 ..."

Search for a conflicting claim: no paper or note disputing Theorem 1.4 was found (arXiv search for "monochromatic arm exponent", web search, 2026-12-10). Confidence: medium. This is a status and wording correction, not a claim that the problem is solved.
