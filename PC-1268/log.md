# PC-1268 log: Chandler wobble Q

## 2026-12-10 R0 setup
- Read BRIEF.md, AUDIT-INTERDISC/tractable.md (item 3) and results_03.md (STILL-OPEN; Q estimates ~60-130 disputed).
- Catalog entry PC-001268 (commons_founding.json, via local cat.json): type numerical_bound, status disputed. Question: what Q characterizes the free mode once forcing is separated, and how precisely can it be inferred despite excitation/response uncertainty.
- Sources: J Geod 2025 (00190-025-02021-w, posed); EPS 2025 (s40623-025-02240-7, progress/restated open); Geod&Geodyn 2026 (NOAA repo 76262, progress); J Geod 2023 (00190-023-01727-z, survey).
- Tracker (gh search, repo OpenRSI-Foundation/physics-commons): "PC-1268", "1268", "wobble", "quality factor", "polar motion", "Chandler" -> no PC-1268 issues. No prior community work.

## Literature read (opened)
- Chen W, Chen Y, Ray J, Luo J, Li JC (2023) J Geod 97:36, doi:10.1007/s00190-023-01727-z (open access, read full text). PM-only "self-consistent traverse" method: T=430.4+-0.5 msd, Q=130+-25 (IFT case, average of COMB2020/IERS 14C04/ITRF2020; uncertainty = max spread between series). Individual: 14C04 T=432.7 Q=95; C01 420.0/120; ITRF2020 428.9/99; COMB2020 427.4/162 (INT case Figs 1-2).
- Yamaguchi R, Furuya M (2025) EPS 77:99, doi:10.1186/s40623-025-02240-7 (read full text). Shows any (P,Q) decomposes PM exactly into free+excited parts; Chen's |v| minima are digit cancellation (D=PQ reproduced trivially). Retracts the Yamaguchi&Furuya 2024 PM-only upper bound on Q, but keeps "Q>100 and Q<25 improbable" from AAM/OAM/HAM comparisons.
- Chen W, Luo J, Ray J, Li J (2026) Geodesy and Geodynamics, doi:10.1016/j.geog.2026.02.002 (NOAA IR 76262; abstract read): claims chi_obs-only estimates valid, chi_geo must use complex TFs; "YF refuted".
- Shi Q, Zhou Y, Chen J et al. (2025) J Geod 99:97, doi:10.1007/s00190-025-02021-w (read; author list beyond the first three truncated on the page): reconstructs CW from GRACE/GFO + ESMGFZ EAM with T=430.4, Q=130; tests Q in {49 (Furuya&Chao 1996), 69 (Xu et al. 2024, T=432.5), 97, 130, 179 (Wilson&Vicente)}; states "Q_c value is not well determined".
- So the dispute: Q ~ 50-180 across methods; key recent conflict Q=130+-25 (PM-only, CCRLL) vs 25<Q<100 (YF, geophysical excitation).
- Nastula & Gross (2015) JGR 120:4474, doi:10.1002/2014JB011825 (read full text): band-limited (0.35-1.36 cpy) excitation-domain residual-power minimisation, 30-d sampling, seasonal harmonics removed, grid T 428-450/Q 10-2000. Preferred AOH (GFZ ERA-40/OMCT/LSDM) mass+motion 1985-2010: T=430.9 (430.2,431.6), Q=127.5 (56.4,255.5) 95%. Same method, other spans: 1991-2010 Q=47.2 (39.8,57.3); 1993-2010 Q=57.3; mass-only 1985-2010 Q=65.2. Their Monte Carlo = white noise at 2% of excitation std (likely optimistic). Their Table 2 (after Gross 2015 Table 11): Gross 2005 A+O 51 yr: 431.9 d, Q=83; Seitz 2012: 432.98, 97; Wilson&Vicente 1990: 433.0+-1.1, 179 (74,789); Furuya&Chao 1996: 433.7+-1.8, 49 (35,100).

## Data (downloaded 2026-12-10 by scripts/download.sh)
- IERS EOP 20 C04 (Paris EOP PC, updated to 2026-11-10): https://hpiers.obspm.fr/iers/eop/eopc04/eopc04.1962-now
- IERS datacenter copy (stale, ends 2025-05-05): https://datacenter.iers.org/data/latestVersion/EOP_20_C04_one_file_1962-now.txt (not used)
- ESMGFZ EAM operational AAM v1.0 03h, OAM v1.0 03h, HAM v1.2 24h, SLAM v1.2 24h, 1976-2026 yearly files: https://rz-vm480.gfz.de/files/ESMGFZ/EAM/operational_{AAM,OAM,HAM,SLAM}/ (SLAM dir also has old v1.1 odd-year files; only v1.2 used)
- SHA256 of every raw file: data/raw/SHA256SUMS

## R1 (2026-12-10)
### Data build
- `python -I scripts/load.py data/raw data/proc/daily.npz` -> 18575 days MJD 42779-61353 (1976-01-02..2026-11-09), no gaps. p = x - i y (mas) at 0h; chi daily means (AAM/OAM trapezoid of 3h samples, HAM/SLAM daily means at 12h). Units mas.
### Estimators (scripts/cw.py)
- Identity: block-mean geodetic excitation chibar_obs = pbar + i w (p_{k+1}-p_k)/Delta with w = 1/sigma_c is LINEAR in w (exact for block means). Hence the classic band-power minimisation (Furuya&Chao 1996, Gross 2005, Nastula&Gross 2015) has a closed form: w = -<X,Y-G>/<X,X> over in-band Fourier coefficients. T = 2pi/Re(1/w), Q = Re(1/w)/(2 Im(1/w)). ("S" estimator; optional free complex gain alpha on chi_geo.)
- "M" estimator: PM domain, exact daily recursion p_{j+1} = a p_j + (1-a) chi_j, free decay + forced(alpha chi_geo) + poly2 + 1..8 cpy harmonics nuisance, in-band (0.35-1.36 cpy prograde) power minimised over (T,1/Q) by grid + Nelder-Mead.
- Bug found+fixed: block-constant forcing in M biased Q by ~4% (Q 80 -> 76.7 at Delta=10) because of HF AAM power; now recursion runs daily and is sampled at block edges.
- Selftest (scripts/sim.py): noise-free synthetic p from real chi_geo + seasonal, truths (432,80),(430.4,130),(434,40): S and M recover T within 0.01 d and Q within 0.01%. PASS.
### First real-data numbers (band 0.35-1.36 cpy, Delta=10 d unless noted)
- S, AOH(mass+motion, no SLAM) 1985-2010: T=432.3, Q=46.6 (N&G 2015 same method+span with old GFZ ERA-40/OMCT models: Q=127.5). 1991-2010: Q=44 (N&G 47.2); 1993-2010: Q=62 (N&G 57.3). Span behaviour reproduced; the 1985-2010 value is model-version dependent.
- S, AOHS 1980-2026.8: T=431.8 Q=54.8; S+gain: T=431.7 Q=64.8 |alpha|=0.816 arg=-5 deg.
- M, AOHS 1980-2026.8: T=431.1 Q=53.0; M+gain: Q=59.3 |alpha|=0.89.
- AO only (no hydrology): Q 61-95; mass terms only: Q 25-50.
- All fixed-gain estimates Q~50-70; no configuration with current ESMGFZ gives Q~130.

## R2 independent re-implementations (scripts/r2.py, does not import cw.py)
- R2a = Nastula&Gross replica: 30-d sampling, Wilson (1985) deconvolution, harmonics 1..8 + poly2 removed, sine multitapers K=5, brute grid T 420-450 (0.1), Q 10-2000 (1). Uses a precomputed 3x3 Gram matrix so the 600k-point grid is instant.
- R2b = PM-domain fit: FFT convolution with exact one-day impulse response, zero-phase Butterworth band-pass (not FFT mask), variable projection + scipy least_squares.
- Bugs found+fixed in R2b during selftest: (i) impulse response shifted by one day; (ii) circular wrap-around of the slowly decaying impulse-response tail (|a|^L ~ 0.03 at Q=130, L=65536) -> truncate h to n+1 lags. After fixes: noise-free synthetic (432,80) -> 432.000/80.00; (430.4,130) -> 430.400/130.00. PASS.
- Finding: R2a on NOISE-FREE synthetic data returns Q=76 (truth 80) and 116 (truth 130): the Wilson-filter/30-day discretisation itself biases Q low by ~5-11% when model excitation is given as interval means.
- Negative control: smoothed multitaper cross-spectral transfer-function fit gives Q~10-25 (even negative): the spectral smoothing bandwidth (~0.17 cpy) >> resonance width (f_c/Q ~ 0.015 cpy) broadens the peak. Spectral-resolution-limited methods cannot measure Q ~ 50-100 from 46 yr of data.
- Real data (results/r2_real.txt), AOHS 1980-2026.8: R2a T=431.9 Q=57 (R1 S: 431.8/54.8); R2b T=431.0 Q=52.0, +gain Q=56.9 |a|=0.876 (R1 M: 431.1/53.0, +gain 59.3/0.891). AOH: R2a 61, R2b 57.0 (R1 S 59.4, M 58.1). Short spans unstable in PM domain (1991-2010: R2b Q=161; 1993-2010: 256), consistent with large statistical spread for ~17-19 yr records.

## Monte Carlo (scripts/mc.py, phase-randomised surrogates of the real daily residual; truth = real S fit T=431.82, Q=54.8; AOHS 1980-2026.8)
- Berkson/missing-excitation (400 S, 80 M): S mean 1/Q 0.0173 (truth 0.0182; Q biased ~5% high), sd 0.0030; M mean 0.0179, sd 0.0029 (unbiased); gains |alpha| = 0.998+-0.065 (S), 1.010+-0.089 (M). T sd 0.7 d.
- Classical/spurious-model-noise (400 S, 80 M): S 0.0184 (unbiased) sd 0.0032; M 0.0183 (unbiased) sd 0.0030; gain fits attenuated |alpha|=0.774+-0.031 (S), 0.756+-0.040 (M) and Q biased high (Sg median 66.5, Mg 62.9).
- Real-data |alpha| = 0.816 (S+gain), 0.891 (M+gain): 2.8 sigma below the Berkson expectation (1.0), 1.4 sigma above the classical expectation (0.77) -> the model-observation mismatch in band behaves mostly like spurious model noise (or a ~20% excess model gain), not like purely missing excitation.
- Fixed-gain M is unbiased under both error types -> chosen as primary estimator. Its sampling spread: Q 16-84% ~ (46-68), 2.5-97.5% ~ (43-75).

## More MC / sensitivity (2026-12-10)
- Gain scenario g=1.22 (model 22% too strong; 400 S, 40 M): fixed-gain S median Q 50.5, M 53.6 (truth 54.8; biased low ~1/g partially); gain fits Sg/Mg median 58.8 with |alpha|=0.82 recovered. Real-data |alpha|~0.82-0.89 is equally consistent with this scenario -> gain ambiguity is a systematic: Q(fixed gain) ~53-55 vs Q(free gain) ~59-65 on the full span.
- Neyman points at Q_true=130 with CONSERVATIVE noise (surrogates of the residual computed AT Q=130, which includes the misfit): Berkson: M median Qhat 211, 2.5% quantile 50.5 (n=50); S 2.5% quantile 59.9. Classical: M 2.5% quantile 61.8, S 62.9. Observed M=53.0, S=54.8 -> Q=130 rejected at roughly p~0.01-0.03 (conservative); see neyman.py for the full belt.
- sensitivity.md (scripts/sens.py): insensitive to band (0.75-0.96 ... 0.05-1.66 cpy), harmonics, poly degree, block length (T within 0.5 d, fixed-gain M Q=53 throughout). Chen-et-al-sized TF change (motion x1.12, mass x1.03): S 54, M 55. Components: AOH 58-59, AO-only 66-71, mass-only 32-50. Spans: 1980-2003.4 S 64/M 52; 2003.4-2026.8 S 31/M 27; 1980-2010 58/60; 1994-2026.8 46/49; 1985-2010 43/61. Free-gain variants 10-40% higher.
- Separate free complex gains for mass and motion terms (scripts/twogain.py, results/twogain.txt): 1980-2026.8 Q=65.4 (gains 0.81, 0.83); 1990-2026.8 Q=70.9; 1980-2003.4 Q=77.5; 2003.4-2026.8 Q=48.6. Data prefer gains < 1 (weaker model excitation), the opposite of the TF increase proposed by Chen et al.
- NCEP/NCAR AAM (AER) on IERS datacenter (https://datacenter.iers.org/data/188/aam.ncep.reanalysis.YYYY) only has files from ~2010 (1976/1980/1990/2000 -> 404) and is atmosphere-only, in angular-momentum units: not used (would only support a weak instrumental-variable test over 2010-2024).

## Split-sample test (scripts/halves.py, results/halves.log; S n=300, M n=40, Berkson surrogates at the full-span fit)
- 1980-2003.4 vs 2003.4-2026.8: S 1/Q 0.0156 vs 0.0324, z=-1.65, two-sided p=0.083; M 0.0192 vs 0.0370, z=-2.21, p=0.025.
- 1980-2010 vs 2010-2026.8: S z=+0.67 (p=0.50); M z=+0.61 (p=0.40).
- Reading: the 2003.4-2026.8 half wants stronger damping (Q~27-31) than the first half (Q~52-64), at the 2-sigma level for M. Mild non-stationary excitation-model error in the 2000s-2010s, consistent with J Geod 2025 (models do not reproduce the 2010s CW amplitude collapse and re-excitation). Not a significant break at 2010.

## R3 clean replay (2026-12-10)
- Fresh re-download: `sh scripts/download.sh r3/raw` -> 205 files, r3/raw/SHA256SUMS. All 205 byte-identical to the R1 files used (data/raw also held the stale datacenter C04 copy and superseded SLAM v1.1, unused).
- `python -I scripts/replay.py r3/raw r3/work > r3/check_output.txt` (1 min 16 s, exit 0): rebuilds daily.npz (18575 days, no NaNs), self-tests S/M/R2b on noise-free synthetic data for (432,80), (430.4,130), (434,40): all PASS (R2a/N&G replica prints 76, 116, 40: the known discretisation bias). Real-data table for AOHS/AOH/AO x five spans reproduces every R1/R2/sensitivity value recorded above (to the printed precision). Note AO-only 2003.4-2026.8 is unstable in the PM domain (M 171, R2b 6142): without hydrology the second half barely constrains damping. Cross-checks S vs R2a (1/Q within 0.003), M vs R2b (1/Q within 0.002, T within 0.5 d) PASS for AOHS and AOH.
- Headline: M, AOHS, 1980-2026.8: T = 431.14 d, Q = 53.0. ALL CHECKS PASSED.

## Neyman belt (scripts/neyman.py, scripts/ci.py -> results/ci.txt)
- Commands: `neyman.py data/proc/daily.npz results/neyman.json 300 40` (nominal+conservative, Q 35..130); `... results/neyman_hiQ.json 150 150 80,100,115,130 conservative`; `... results/neyman_loQ.json 300 40 25,30 conservative`. Same seeds per (mode, Q) -> the runs are nested (checked: first 150 S / first 40 M identical); ci.py keeps the longest list per point.
- ci.py bug found+fixed: keys "conservative:130" vs "conservative:130.0" were not merged; keys now normalised to float. Tail-probability interpolation now uses monotone envelopes (the conservative belt saturates at low Q: S mean 1/Qhat 0.0267, 0.0269, 0.0246 at Q 25, 30, 35), which can only widen the interval.
- Observed 1/Q: S 0.01825 (Q 54.8), M 0.01886 (Q 53.0). Central intervals from empirical tail probabilities:
  - nominal noise (surrogates of the best-fit residual): S 68% [41,63], 95% [36,78]; M 68% [44,63], 95% [36,76].
  - conservative noise (surrogates of the residual at the tested Q): S 68% [39,66], 95% [<=25,96]; M 68% [<=25,76], 95% [<=25,>=130].
- One-sided P(1/Qhat >= observed | Q_true): Q=100: 0/300 (nom S), 0/40 (nom M), 0.017 (cons S, n=300), 0.053 (cons M, n=150); Q=130: 0/300, 0/40, 0.007 (n=300), 0.040 (n=150, MC error ~0.016).
- Gaussian belt inversion agrees except conservative M, where the 1/Qhat distribution is skewed (Gaussian gives 95% upper 105; empirical tail >=130).
- Reading: statistically Q~40-65 (68%); Q=130 is disfavoured in every variant (one-sided p <= 0.04) but not excluded at 95% two-sided by the most conservative variant (M with null-residual noise). Q=100 is not excluded by the conservative M belt either.

## Verdict (2026-12-10)
- Primary estimate (fixed-gain M, AOHS = ESMGFZ AAM+OAM+HAM+SLAM, 1980.0-2026.8, band 0.35-1.36 cpy): T = 431.1 d, Q = 53. Independent excitation-domain closed form S: T = 431.8 d, Q = 55. R2 re-implementations: 431.0/52 (PM domain), 431.9/57 (N&G-type replica).
- T: MC sd 0.7 d; estimator spread 431.0-431.9 d -> T = 431.1 +- 0.7 (stat) +- 0.5 (method) d.
- Q: 68% CI ~[40,65] (S conservative and both nominal belts); 95% upper limit 76-96 in three belt variants, >=130 in the most conservative one. Systematic envelope across defensible excitation-model choices (components, free gain, TF change, sub-spans): ~27-86 (second half 27-31; free-gain pre-2010 76-86); AO-only 2003.4-2026.8 unstable.
- Relative to the dispute: supports the excitation-based range of Yamaguchi&Furuya 2025 (25<Q<100); disfavours Q=130+-25 (Chen et al. 2023) at one-sided p 0.00-0.04 depending on the noise model; the Nastula&Gross 2015 Q=127.5 (1985-2010) does not reproduce with current ESMGFZ models (same method+span: 47; replica 57). Data prefer weaker (gain ~0.8-0.9), not stronger, model excitation.
- Contribution class: honest partial result (updated refit + realistic uncertainty + methodological findings). Package: submissions/PC-1268/.

## Packaging (2026-12-10)
- twogain.py imported cw via a cwd-relative path ("scripts"); changed to the __file__-relative path used by the other scripts. Re-run from the package root reproduces results/twogain.txt byte-identically. Packaged ci.py reproduces results/ci.txt byte-identically.
- Package: submissions/PC-1268/ (README.md, log.md, check_output.txt = R3 replay + CI output, submission/scripts, submission/results, submission/raw_data_SHA256SUMS, issue_draft.md, SHA256SUMS). Nothing posted.
