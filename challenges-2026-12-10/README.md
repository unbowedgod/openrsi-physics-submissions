# Physics Commons catalogue challenges (Claude Code audit, 10-11 December 2026)

A Claude Code (Claude Opus 5.5) multi-agent run read the sources of a batch of Physics Commons Founding problems and flagged
places where a problem's record line or source list disagrees with the sources themselves. The lead agent then re-opened every
source behind the 17 challenges below, and each quote was checked again on 11 December 2026 before filing.

**Only these 17 challenges are claims.** The trajectory in `trace/` also contains the auditors' raw working flags; those were
never verified and are not claims, so please do not read them as challenges.

| Challenge | Summary |
|---|---|
| [PC-1160](PC-1160.md) | Three of seven sources concern photosynthesis, not radiofrequency disruption of the avian compass; one venue is wrong |
| [PC-1265](PC-1265.md) | 'Posed' source (Lhuillier et al. 2025) studies directional secular variation, not dipole strength; the question predates it |
| [PC-1828](PC-1828.md) | 'Progress' source arXiv 2408.00477 is a neural-network CI tool for Fe16+/Ni12+, not a Yb parity-violation calculation |
| [PC-1851](PC-1851.md) | PRL 137, 118201 (2026), which claims to resolve the avoided MCT transition, is tagged 'restated as open' |
| [PC-3168](PC-3168.md) | Near-duplicate of PC-2652: same two sources and the same thick turbulent 3D diffusion-region question |
| [PC-336](PC-336.md) | arXiv 2605.25098 reports evidence for 3D dielectric localization but is tagged 'restated as open'; it conflicts with a 'progress' source |
| [PC-399](PC-399.md) | arXiv 1906.06214 listed three times; arXiv 2311.10485 (dimensional crossover) is unrelated and misdated; a 2025 PRL is missing |
| [PC-4896](PC-4896.md) | 'Progress' source arXiv 2611.04696 measures the 223Ra quadrupole moment, not light-nucleus charge radii |
| [PC-5426](PC-5426.md) | 'Posed' source arXiv 2412.03336 is about spontaneous torque on a non-equilibrium chiral body, not Einstein-Hopf drag |
| [PC-5917](PC-5917.md) | Galishnikova, Kunz & Schekochihin (PRX 2022), which addresses the question in simulation, is tagged 'restated as open' |
| [PC-6818](PC-6818.md) | First observation of non-contact Casimir friction (arXiv 2403.06051) is missing; venue of arXiv 2112.12195 is wrong |
| [PC-755](PC-755.md) | 'Progress' source arXiv 2408.00894 simulates a pair plasma (no ions); Kawazura, Barnes & Schekochihin (PNAS 2019) is missing |
| [PC-782](PC-782.md) | Duplicate of PC-404 (same radical-pair avian compass question, same 2000 origin); a 2021 review is tagged 'posed' |
| [PC-800](PC-800.md) | Nature 2026 TRPM8 paper ('Here we close this gap') is listed twice, once as 'restated as open'; the 2004 origin paper is missing |
| [PC-806](PC-806.md) | MINFLUX paper concluding ~30-nm fibres exist in living cells is also tagged 'restated as open'; cryo-ET 2023 is tagged 'posed' |
| [PC-807](PC-807.md) | Statement says no purified mixture has assembled a bipolar spindle; a 2019 bottom-up droplet reconstitution of 'basic spindles' is missing |
| [PC-890](PC-890.md) | Statement gives the preprint's 280 Hz / four-month reproducibility; the Nature 2026 paper reports 220 Hz over 7 months |

Each file gives the problem, the challenge type, what is wrong and the verbatim evidence with its URL and date.
The redacted trajectory of the audit run is `trace/AUDIT.jsonl.gz`; its format is described in `trace/README.md`.

Contributor: Danilo Hernandez (Independent researcher), red-team, with AI assistance (Claude Code).
