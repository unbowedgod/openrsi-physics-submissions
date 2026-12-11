# PC-1268 · Chandler wobble Q from 46 years of polar motion and current geophysical excitation

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/539

Fitting the Chandler period $T$ and quality factor $Q$ jointly against the summed ESMGFZ atmospheric, oceanic, hydrological and sea-level excitation (AAM+OAM+HAM+SLAM), with IERS EOP 20 C04 polar motion over 1980.0–2026.8, gives **$T = 431.1 \pm 0.7$ d and $Q = 53$**. The 68% Neyman interval for $Q$ is about $[40, 65]$ in three of four noise models, and $[\le 25, 76]$ in the widest. The 95% upper limit is 76–96 in three of four noise models and at least 130 in the most conservative one. $Q = 130$ is disfavoured in all four estimator and noise-model combinations of the belts, at one-sided $p \le 0.04$ (Monte Carlo error up to about 0.016), and only conditionally on the ESMGFZ excitation models. Across defensible excitation-model choices the systematic spread (about 27–86) is as large as the statistical one. [Official catalog, entry 1268](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [Problem page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1268)

The catalog lists the problem as `numerical_bound` with status `disputed`. Chen et al. (2023) estimated $Q = 130 \pm 25$ ($T = 430.4$ d) from observed polar motion alone. Yamaguchi and Furuya (2025) showed that polar motion alone cannot constrain $Q$ and kept $25 < Q < 100$ from geophysical excitation. This package refits $Q$ from the public series with two independent estimators in two domains, puts a realistic uncertainty on it, and examines why published values differ. It does not claim to settle the dispute: it is one more estimate, conditional on one excitation provider. Its main limit is the excitation model itself.

**Published values for comparison** (Q with the interval given by the authors; T in days). All were read in the sources listed below.

| Source | T (d) | Q |
|---|---|---|
| Furuya & Chao (1996), quoted in Chen et al. (2023) | 433.7 ± 1.8 | 49 (35–100) |
| Kuehne et al. (1996), quoted in Chen et al. (2023) | 439.5 ± 2.1 | 72 (30–500) |
| Gross (2005), Seitz et al. (2012), quoted in Chen et al. (2023) | 429.4–433.0 | 83–107 |
| Bizouard (2020), quoted in Chen et al. (2023) | 432–435 | 43–102 |
| Nastula & Gross (2015) | 430.9 ± 0.7 | 127 (56, 255) |
| Chen et al. (2023), polar motion only, self-consistent transfer functions | 430.4 | 130 ± 25 |
| Na & Yi (2025), frequency-domain excitation model | 433.2 ± 1.4 | 63 ± 17 |
| **This package** (M, ESMGFZ AOHS, 1980–2026.8) | 431.1 ± 0.7 | 53 (nominal 68%: 44–63; conservative 68%: ≤25–76) |

Our Q is within the published spread, at the low end, and consistent with Furuya & Chao (1996), Na & Yi (2025) and Yamaguchi & Furuya's 25 < Q < 100. It is lower than Nastula & Gross (2015) and Chen et al. (2023); see item 4 below and the limits for why model dependence, not sampling, is the main reason.

## Result

Joint fits of $(T, Q)$ use AOHS excitation (ESMGFZ AAM+OAM+HAM+SLAM, mass and motion terms), the span 1980.0–2026.8 and the prograde band 0.35–1.36 cpy. Seasonal harmonics 1–8 cpy and a quadratic trend are projected out. [Replay output](check_output.txt)

| Estimator | Domain | T (d) | Q |
|---|---|---|---|
| **M** (primary), exact daily recursion, fixed gain | polar motion | **431.1** | **53.0** |
| S, closed-form band-power fit | excitation | 431.8 | 54.8 |
| R2b, independent rewrite (FFT convolution, Butterworth band-pass, variable projection) | polar motion | 431.0 | 52.0 |
| R2a, Nastula–Gross-type replica (30-d sampling, Wilson filter, multitapers, grid) | excitation | 431.9 | 57 |
| M / S with a free complex gain α on the model excitation | both | 431.2 / 431.7 | 59.3 (abs α 0.89) / 64.8 (abs α 0.82) |

M is primary because Monte Carlo shows it is unbiased under both missing-excitation (Berkson) and spurious-model-noise (classical) errors. S is about 5% high under Berkson errors. Free-gain fits are biased high under classical errors.

**Uncertainty (Neyman belts).** The pole is simulated at each true $Q$ with the real excitation plus phase-randomised surrogates of the real daily excitation residual, and then re-estimated. There are two noise models. *Nominal* uses the residual at the best fit. *Conservative* uses the residual recomputed at the tested $Q$, so it also contains that hypothesis's misfit. Intervals come from empirical tail probabilities. [Belt tables](submission/results/ci.txt) · [Belt code](submission/scripts/neyman.py)

| Noise model | Estimator | 68% CI | 95% CI | P(1/Q̂ ≥ obs ∣ Q=100) | P(1/Q̂ ≥ obs ∣ Q=130) |
|---|---|---|---|---|---|
| nominal | S (n=300) | [41, 63] | [36, 78] | 0/300 | 0/300 |
| nominal | M (n=40) | [44, 63] | [36, 76] | 0/40 | 0/40 |
| conservative | S (n=300; 150 at Q=115) | [39, 66] | [≤25, 96] | 0.017 | 0.007 |
| conservative | M (n=40; 150 at Q≥80) | [≤25, 76] | [≤25, ≥130] | 0.053 | 0.040 |

The period's Monte Carlo standard deviation is 0.7 d. The four estimators span 431.0–431.9 d.

**Systematics.** Values are S / M, fixed gain unless noted. [Full sensitivity table](submission/results/sensitivity.md) · [Separate mass/motion gains](submission/results/twogain.txt)

| Variation | Q |
|---|---|
| band (0.75–0.96 … 0.05–1.66 cpy), harmonics, trend degree, 5-d vs 10-d blocks | 53–59 / 53 |
| AOH (no SLAM) · AO only (no hydrology) | 59 / 58 · 66 / 71 |
| all model excitation ×0.9 · ×1.1 | 59 / 55 · 51 / 51 |
| motion terms ×1.12, mass terms ×1.03 (transfer-function change of the size discussed by Chen et al. 2023) | 54 / 55 |
| free complex gain on all excitation, which absorbs any common transfer-function rescaling | 65 / 59 |
| separate free complex gains for mass and motion (S) | 65 (gains 0.81, 0.83) |
| 1980–2003.4 · 2003.4–2026.8 | 64 / 52 · 31 / 27 |
| 1980–2010 · with free gain | 58 / 60 · 78 / 86 |
| 1985–2010, the Nastula & Gross span | 43 / 61 (their 127.5 with older GFZ models) |

The split-sample test compares the two halves (1980–2003.4 against 2003.4–2026.8) using simulated differences. It gives $z = -1.65$ ($p = 0.08$) for S and $z = -2.21$ ($p = 0.03$) for M. This suggests mildly non-stationary excitation-model error. That is qualitatively consistent with Shi et al. (2025), who report that fluid models disagree with the observed wobble at times, especially in hydrology and cryosphere, and that the post-2015 disappearance and re-excitation needs GRACE/GFO-based mass forcing. We did not test this ourselves. There is no significant break at 2010 ($z \approx 0.6$). [Split-sample output](submission/results/halves.log)

## Findings beyond the number

1. **Closed form for the classic estimator.** The block-mean geodetic excitation is $\bar\chi_{obs} = \bar p + i\,w\,(p_{k+1}-p_k)/\Delta$ with $w = 1/\sigma_c$ and $\sigma_c = (2\pi/T)(1 + i/2Q)$. It is linear in $w$ and exact for block means. In-band residual-power minimisation (Furuya & Chao 1996; Gross 2005; Nastula & Gross 2015, as described in the last) is therefore a single complex least-squares solve, with $T = 2\pi/\mathrm{Re}(1/w)$ and $Q = \mathrm{Re}(1/w)/(2\,\mathrm{Im}(1/w))$. [cw.py](submission/scripts/cw.py)
2. **The interval-mean discretisation biases Q low.** The Nastula–Gross-type replica (30-d sampling with the Wilson deconvolution filter) returns $Q = 76$ for a noise-free truth of 80, and 116 for a truth of 130. The S, M and R2b estimators recover the truth to 0.01 d in $T$ and 0.01 in $Q$. [Replay self-tests](check_output.txt)
3. **Smoothed cross-spectral fits cannot measure Q here.** A multitaper transfer-function fit gives $Q \approx 10$–25. Its smoothing bandwidth (about 0.17 cpy) is more than ten times the resonance width $f_c/Q \approx 0.015$ cpy, so it was kept only as a negative control. [R2 code](submission/scripts/r2.py)
4. **The Nastula & Gross (2015) value is model-version dependent.** Their preferred AOH 1985–2010 estimate, $Q = 127.5$ (95% 56.4–255.5), used older GFZ models. With current ESMGFZ series the same method and span give 47 (S) and 57 (replica). Their short-span values (1991–2010: 47.2; 1993–2010: 57.3) are reproduced at 44 and 62. Their Monte Carlo used white noise at 2% of the excitation standard deviation. Surrogates of the real residual give $\mathrm{sd}(1/Q) \approx 0.003$ (about ±16% at $Q = 55$), with a long upper tail.
5. **The data want weaker, not stronger, model excitation.** Free complex gains fit at 0.8–0.9. A Berkson (missing-excitation) error would give about 1.0, while a classical (spurious-noise) error or about 20% excess model gain gives 0.76–0.82 in simulation. Increasing the transfer functions, as Chen et al. propose, moves the fit the other way.

## Limits

- The result is conditional on the ESMGFZ models. The dominant uncertainty is excitation-model error (span dependence, gain, missing or mis-modelled processes), not sampling. The conservative M belt does not exclude $Q = 130$ at 95% two-sided. In that belt $Q = 100$ has one-sided $p = 0.05$.
- Chen et al. (2026) argue that estimates from model excitation (our approach) are valid only if the model excitation is recomputed with complex transfer functions, and that observed-excitation estimates are more reliable. ESMGFZ series use their own transfer functions, which we cannot change except by the gain and mass/motion rescalings in the systematics table (Q 54–65). Only the abstract of that paper was read. This is a live part of the dispute, and our result does not address it.
- Only one excitation provider was used. NCEP/NCAR atmospheric series on the IERS data centre start around 2010 and cover the atmosphere only, so they were not used.
- The Monte Carlo noise is stationary phase-randomised surrogates, which do not model the non-stationarity seen in the split-sample test. The M belts use 40–150 simulations per point. At $p = 0.04$ and $n = 150$ the Monte Carlo error is about 0.016.
- Polar-motion-only estimation (Chen et al. 2023) was not re-run as an estimator. Yamaguchi & Furuya (2025) show any $(T, Q)$ decomposes the record exactly, which this package agrees with.

## Verification status

The catalog gives no checking program for PC-1268. The checks are internal and listed below.

- **R1.** Two estimators (S, M) on noise-free synthetic data from the real excitation recover $(432, 80)$, $(430.4, 130)$ and $(434, 40)$ exactly.
- **R2.** Two independently written re-implementations (R2a, R2b in `r2.py`, which does not import the R1 code) agree with R1: S against R2a within 0.003 in $1/Q$, and M against R2b within 0.002 in $1/Q$ and 0.5 d in $T$.
- **R3.** A clean replay from a fresh download reproduces every point estimate, and all checks pass. The 205 raw files of the fresh download were byte-identical to the first download. [check_output.txt](check_output.txt) · [Work log](log.md)

## Reproduce

Requirements are Python 3.11 with NumPy 2.4 and SciPy 1.17, plus `sh` and `curl`. The recorded runs used Python 3.11.15, NumPy 2.4.6 and SciPy 1.17.1 on Windows (Git Bash), single process. From the package root:

~~~sh
sh submission/scripts/download.sh raw                 # IERS C04 + ESMGFZ EAM, about 60 MB
python -I submission/scripts/replay.py raw work       # about 1.5 min; exit 0 = all checks pass
python -I submission/scripts/ci.py submission/results/neyman.json submission/results/neyman_hiQ.json submission/results/neyman_loQ.json
~~~

The raw files are not redistributed. Their SHA-256 at retrieval (2026-12-10) is in [raw_data_SHA256SUMS](submission/raw_data_SHA256SUMS). Both sources are operational and updated, so a later download appends recent days to C04 and to the 2026 ESMGFZ files. The analysis window ends at 2026.8 (data run to MJD 61353, 2026-11-09). Sources: [IERS EOP 20 C04](https://hpiers.obspm.fr/iers/eop/eopc04/eopc04.1962-now) · [ESMGFZ EAM operational products](https://rz-vm480.gfz.de/files/ESMGFZ/EAM/)

The Monte Carlo runs (each up to about 15 min on one core) regenerate the stored results from `work/daily.npz` created by the replay:

~~~sh
D=work/daily.npz; S=submission/scripts; R=submission/results
python -I $S/mc.py $D $R/mc_berkson.json berkson 400 80
python -I $S/mc.py $D $R/mc_classical.json classical 400 80
python -I $S/mc.py $D $R/mc_gain122.json gain 400 40 1.22
python -I $S/mc.py $D $R/mc_berkson_Q130.json berkson 300 50 1.0 1980 2026.8 - 130
python -I $S/mc.py $D $R/mc_classical_Q130.json classical 300 50 1.0 1980 2026.8 - 130
python -I $S/mc.py $D $R/mc_berkson_Q100.json berkson 300 40 1.0 1980 2026.8 - 100
python -I $S/neyman.py $D $R/neyman.json 300 40
python -I $S/neyman.py $D $R/neyman_hiQ.json 150 150 80,100,115,130 conservative
python -I $S/neyman.py $D $R/neyman_loQ.json 300 40 25,30 conservative
python -I $S/halves.py $D $R/halves.json 300 40
python -I $S/sens.py $D $R/sensitivity.md
python -I $S/twogain.py $D > $R/twogain.txt
python -I $S/r2.py $D > $R/r2_real.txt
~~~

All seeds are fixed. `mc_summary.py` prints summaries of the `mc_*.json` files.

## Sources

- Chen W, Chen Y, Ray J, Luo J, Li J (2023). Free decay and excitation of the Chandler wobble: self-consistent estimates of the period and quality factor. J Geod 97:36. [doi:10.1007/s00190-023-01727-z](https://doi.org/10.1007/s00190-023-01727-z)
- Yamaguchi R, Furuya M (2025). Can we estimate the period and quality-factor of the Chandler wobble using only the observed polar motion data? Earth Planets Space 77:99. [doi:10.1186/s40623-025-02240-7](https://doi.org/10.1186/s40623-025-02240-7)
- Chen W, Luo J, Ray J, Li J (2026). On estimating period and quality factor of Chandler wobble. Geodesy and Geodynamics (online 21 April 2026); abstract only read (argues that observed-excitation estimates are valid and that model excitation needs complex transfer functions). [doi:10.1016/j.geog.2026.02.002](https://doi.org/10.1016/j.geog.2026.02.002)
- Shi Q, Zhou Y, Chen J, et al. (2025). Recent disappearing and re-excited Earth's Chandler wobble: contributions from GRACE/GFO hydrological and cryospheric mass changes. J Geod 99:97. [doi:10.1007/s00190-025-02021-w](https://doi.org/10.1007/s00190-025-02021-w)
- Na S-H, Yi Y (2025). Main oscillatory polar motion of the Earth and its excitation: investigation in both the frequency and time domains. J Astron Space Sci 42(3):63-76. [doi:10.5140/JASS.2025.42.3.63](https://doi.org/10.5140/JASS.2025.42.3.63). Abstract and results (T = 433.2 ± 1.4 d, Q = 63 ± 17) read.
- Nastula J, Gross R (2015). Chandler wobble parameters from SLR and GRACE. J Geophys Res Solid Earth 120:4474–4483. [doi:10.1002/2014JB011825](https://doi.org/10.1002/2014JB011825). Values for Furuya & Chao (1996), Gross (2005) and Wilson & Vicente (1990) are quoted from its Table 2.

The SHA-256 manifest covers every delivered file except itself. Verify it with `sha256sum --check SHA256SUMS` from the package root. [Issue draft](issue_draft.md) · [File hashes](SHA256SUMS)
