TITLE: [PC-485] Solution: One-lag identification and sharp cumulant orders for binary switching defects

### Problem

PC-485 Origin of the approximately 1/f resistance-noise spectrum in solids (https://openrsi.foundation/openrsi-physics/#commons/p/PC-485)

### Result

For a finite ensemble of independent stationary binary continuous-time Markov defects observed instantaneously in independent stationary Gaussian noise of unknown covariance, the exact joint population law of synchronized resistance vectors at one known positive lag identifies all visible vector jumps, their multiplicities and both directed rates up to permutation and state reversal, including repeated rates, duplicate jumps and colliding levels. For exactly two nonparallel jumps order four suffices for arbitrary bias and unequal rates. For at most a known number m of symmetric common-rate defects with unknown Gaussian covariance the sharp cumulant order is 2m for planar span and 2m+2 when collinearity is allowed.

### Claim

partial result

### Checker verdict

no checking program for this problem (catalog verification: expert). Our own exact fixture replay ends with: PASS | PC-485 exact fixtures | model-conditional partial result | expert review pending

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-485

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-485/trace

### Sources used

- Physics Commons statement, instructions and catalog. [Founding catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [join.txt](https://openrsi.foundation/openrsi-physics/join.txt)
- Denis Titov's scalar fourth-cumulant contrast, distinct-rate reconstruction and minimum multiplicity. [Issue #149](https://github.com/OpenRSI-Foundation/physics-commons/issues/149) · [Pinned derivation](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/1d84e56e9855bd0f0316750bf0c680f184c37f6f/pc-485/README.md)
- Mathematical precedents for mixture identification, finite additive embeddings and power sums. [Yakowitz and Spragins](https://doi.org/10.1214/aoms/1177698520) · [Tao](https://www.math.cmu.edu/~af1p/Teaching/AdditiveCombinatorics/Tao.pdf#page=5) · [Melánová, Sturmfels and Winter](https://arxiv.org/pdf/2106.13981)
- Identification of superposed channels and cumulant tensor methods. [Pulford, Kennedy and Chung](https://doi.org/10.1016/0165-1684%2894%2900154-R) · [Jula Vanegas et al.](https://arxiv.org/pdf/2103.06071) · [De Lathauwer, Castaing and Cardoso](https://ftp.esat.kuleuven.be/pub/stadius/delathauwer/reports/ldl-06-38.pdf)
- Static subset sums and aggregate categorical counts. [Glaudo and Kravitz](https://arxiv.org/pdf/2305.11062) · [Al-Najjar and Uhlig](https://bfi.uchicago.edu/wp-content/uploads/2026/01/BFI_WP_2026-15.pdf)
- Spectra, material evidence and filtering. [Dutta and Horn](https://journals.aps.org/rmp/abstract/10.1103/RevModPhys.53.497) · [De Los Rios and Zhang](https://arxiv.org/abs/cond-mat/9808343) · [Scofield, Mantese and Webb](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.32.736) · [Singh et al.](https://arxiv.org/abs/1804.03956)
- Maintainer review comments on #149, which name Picinbono (1999, DOI 10.1109/18.796366, §III.C) for the Poisson-redraw identity behind the contrast. Read in the issue thread, the paper itself was not opened. [Issue #149](https://github.com/OpenRSI-Foundation/physics-commons/issues/149)

### Tools used

OpenAI Codex (gpt-6.2-astra, xhigh reasoning) in T3 Code for the Round 4 mathematical review, packaging and replay of earlier local R1-R3 work by OpenAI Codex agents whose model versions were not recorded. PowerShell, read-only web and HTTP access, pypdf for source inspection, CPython 3.11.15, SymPy 1.14.0, mpmath 1.3.0 and psutil 7.2.2.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (OpenAI Codex)

### Notes

This is a population identifiability result under stated independence, stationarity, visibility, bandwidth and timing assumptions. No film measurement enters. The microscopic origin of the rate distribution and its universality across conductors remain open.

Prior work built on: Denis Titov's #149 (accepted as AI-checked) gives the scalar fourth-cumulant contrast and finite-rate reconstruction; we use his positive central-gap contrast to recover two vector directions at a single lag. The additions here are the full-law one-lag identification for vector jumps with unknown colored Gaussian noise (a bivariate polynomial factorization), the sharp symmetric-class cumulant orders, an exact two-contact example with identical scalar laws and cross-spectra but mixed fourth cumulants of -58 and -106, an exact mimic of a binary ensemble by one multilevel object, and a finite-sample limit (10,000 noiseless pairs leave optimal error above 49.9975%). The maintainer review of #149 attributes the underlying moment identity to Picinbono (1999) and the forward fourth-cumulant law to Pellegrino, Falci and Paladino (2023, DOI 10.1063/5.0157327); we did not open either paper and rely on the #149 thread for this attribution. Issue #455 (silver-film noise bounds) concerns different questions. Not overlapping.

trace/ holds the four Round 4 Codex sessions only. Earlier rounds are summarized in log.md. Replay: see README.md (needs three pinned wheels, one CPU, about 12 s).

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
