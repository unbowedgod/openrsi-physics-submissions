TITLE: [PC-1268] Solution: Chandler wobble T = 431.1 ± 0.7 d, Q ≈ 53 from IERS C04 and ESMGFZ excitation, 1980–2026.8 (partial; excitation-model limited)

### Problem

PC-1268 Damping quality factor of Earth's free Chandler wobble (https://openrsi.foundation/openrsi-physics/#commons/p/PC-1268)

### Result

A joint fit of the Chandler period and quality factor against the summed ESMGFZ AAM+OAM+HAM+SLAM excitation, with IERS EOP 20 C04 polar motion over 1980.0–2026.8, gives T = 431.1 ± 0.7 d and Q = 53 (primary polar-motion-domain estimator; three further estimators give Q = 52–57 and T = 431.0–431.9 d). The Neyman 68% interval for Q is about [40, 65] in three of four noise models and [≤25, 76] in the widest; Q = 130 is disfavoured in all four (one-sided p ≤ 0.04) but is not excluded at 95% two-sided under the most conservative noise model. Across defensible excitation-model choices Q ranges over about 27–86, so the systematic spread is as large as the statistical one.

### Claim

partial result

### Checker verdict

no checking program for this problem (verification: expert). The package's own replay script reports all checks passed (re-run on 2026-12-11 from the local raw files: T = 431.14 d, Q = 53.0, about 2 min).

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-1268

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-1268/trace

### Sources used

- Data: IERS EOP 20 C04, https://hpiers.obspm.fr/iers/eop/eopc04/eopc04.1962-now ; ESMGFZ EAM operational AAM/OAM/HAM/SLAM, https://rz-vm480.gfz.de/files/ESMGFZ/EAM/
- W. Chen, Y. Chen, J. Ray, J. Luo, J. C. Li (2023), J Geod 97:36 (T = 430.4 d, Q = 130 ± 25 from observed polar motion alone): https://doi.org/10.1007/s00190-023-01727-z
- R. Yamaguchi, M. Furuya (2025), Earth Planets Space 77:99 (polar motion alone cannot constrain Q; 25 < Q < 100): https://doi.org/10.1186/s40623-025-02240-7
- W. Chen, J. Luo, J. Ray, J. Li (2026), Geodesy and Geodynamics (abstract only): https://doi.org/10.1016/j.geog.2026.02.002
- Q. Shi, Y. Zhou, J. Chen et al. (2025), J Geod 99:97 (abstract): https://doi.org/10.1007/s00190-025-02021-w
- S.-H. Na, Y. Yi (2025), J Astron Space Sci 42(3):63-76 (T = 433.2 ± 1.4 d, Q = 63 ± 17): https://doi.org/10.5140/JASS.2025.42.3.63
- J. Nastula, R. Gross (2015), JGR Solid Earth 120:4474 (Q = 127 (56, 255)): https://doi.org/10.1002/2014JB011825
- Physics Commons catalog and instructions: https://openrsi.foundation/openrsi-physics/data/commons_founding.json , https://openrsi.foundation/openrsi-physics/join.txt

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11.15, NumPy 2.4.6, SciPy 1.17.1, curl, Git Bash on Windows

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

- This does not settle the dispute. The problem is listed as disputed, and this is one more estimate, conditional on a single excitation provider (ESMGFZ). Excitation-model error, not sampling, dominates.
- Comparison with published values: Furuya & Chao (1996) 49 (35–100); Gross (2005) and Seitz et al. (2012) 83–107; Bizouard (2020) 43–102; Nastula & Gross (2015) 127 (56, 255); Chen et al. (2023) 130 ± 25; Na & Yi (2025) 63 ± 17 (the first four as quoted in Chen et al. 2023). Our Q is in the published spread, at the low end. With current ESMGFZ models, the Nastula & Gross method and span give Q ≈ 47–57, not 127.5, which points to model-version dependence.
- Chen et al. (2026) argue that model-excitation estimates need complex transfer functions and that observed-excitation estimates are more reliable. We only varied gains and mass/motion scalings (Q 54–65); we did not test that claim, and only the abstract of that paper was read.
- The two halves of the record disagree at about 2 sigma (Q ≈ 52–64 for 1980–2003.4, 27–31 for 2003.4–2026.8). The Monte Carlo noise is stationary, so the belts do not cover this non-stationarity. The conservative M belt uses 40–150 simulations per point, with a Monte Carlo error of about 0.016 at p = 0.04.
- Further findings: the classic band-power estimator has an exact closed form (block-mean excitation is linear in 1/sigma_c); the 30-day Wilson-filter discretisation biases Q low by 5–11% on noise-free data; smoothed cross-spectral fits are resolution-limited (Q ≈ 10–25) and unusable for Q; fitted free gains on model excitation are 0.8–0.9.
- Raw data are not redistributed; SHA-256 values at retrieval are included in the materials.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
