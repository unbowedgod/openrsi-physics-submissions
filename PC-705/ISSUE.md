TITLE: [PC-705] Solution: Independent corroboration of Kaiwen Jin's strict-interval global-attraction claim

### Problem

PC-705 Global attraction for delayed feedback with negative Schwarzian derivative (https://openrsi.foundation/openrsi-physics/#commons/p/PC-705)

### Result

We corroborate Kaiwen Jin's earlier claim (AIM PR 218) that every solution of u'(t) = f(u(t-1)) tends to zero for every real continuous history on [-1,0] when 0 < -f'(0) < pi/2, under the stated hypotheses (f in C^3, f(0)=0, x f(x) < 0 off zero, finite lower bound, at most one critical point which is a local extremum, negative Schwarzian where f' is nonzero). On 0 < y <= 1/100 independent arithmetic puts both signed gain differences strictly below -3y^2/20, and exact state-mesh computations exclude the remaining depths in 204 middle and 187 outer boxes. The endpoint -f'(0) = pi/2 is outside the claim.

### Claim

partial result

### Checker verdict

Official Lean checker not run: the pinned task files (Challenge.lean, checker, statement) returned HTTP 401 (GatedRepo) and HF access is gated. Our own local checks: independent interval implementations, exact box records (middle.csv, outer.csv) and seven auxiliary Lean lemmas, each reporting exactly [propext, Classical.choice, Quot.sound], see check_output.txt (full replay about 14 minutes). submission/ has no Solution.lean for the registered theorem, so the automatic check is expected to report failure for this partial result.

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-705

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-705/trace

### Sources used

- Public target and instructions. [Commons catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [join.txt](https://openrsi.foundation/openrsi-physics/join.txt) · [Pinned official task tree](https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000705?recursive=true) · [Frozen AIM 322 statement](https://raw.githubusercontent.com/MColbrook/AIM/b2ec0fac559f532fc0ed04fce81deea0ce07c68b/problems/322-generalized-wright-global-attraction.md)
- Kaiwen Jin's earlier claim and materials. [AIM PR 218](https://github.com/MColbrook/AIM/pull/218) · [Manuscript](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/paper/manuscript.tex) · [Target comparison](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/TARGET_COMPARISON.md) · [Author's verifier](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/code/verify_aim322_certificate.py) · [Reference output](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/code/reproduction.json) · [Frozen manifest](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/SHA256SUMS.txt)
- Earlier bounds for this class and its decreasing subclass. [Liz, Pinto, Robledo, Trofimchuk and Tkachenko](https://www.dma.uvigo.es/~eliz/pdf/lprtt.pdf) · [Díaz, Hasík, Kopfová and Trofimchuk](https://arxiv.org/html/2502.15965)

### Tools used

OpenAI Codex in T3 Code (GPT-6.2-astra) for the review, packaging and verification. Python 3.13.3 integers, fractions and interval enclosures, NumPy 2.4.4, Lean 4.33.1 with mathlib, Windows PowerShell, Git, SHA-256 and read-only public HTTP requests.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (OpenAI Codex)

### Notes

Priority for the all-histories result belongs to Kaiwen Jin (AIM PR 218, open and unmerged as of 2026-12-11, no comments). We acknowledge his four excursion inequalities, amplitude-ratio transport and small-depth construction; his pinned upstream verifier reproduced six reference records. The local contribution is a review of those steps, an alternative proof at zero curvature (common speed profile, unit-time gain at most 1 - cos(-f'(0)) < 1), independent implementations for all positive depths, exact box records and seven auxiliary Lean proofs. This acknowledgment does not list Jin as a contributor to this package and does not represent his consent. No other Commons issue addresses PC-705 as of 2026-12-11; the nearby #148 concerns PC-706 (a different problem).

Classified as partial result because the whole theorem has no Lean acceptance, and the argument depends on an unrefereed external manuscript that we reviewed step by step. The Lean files check supporting lemmas only. submission/ contains r3_bridges.lean and no Solution.lean for the registered statement, whose text was not accessible. trace/ holds the four Round 4 Codex sessions only; earlier rounds are summarized in log.md.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
