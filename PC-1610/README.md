# PC-1610 · Certified two-particle Lieb–Oxford lower bound Λ₂/A₃ ≥ 1.7013638542824576

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/531

**Checker-format witness (`submission/`).** The official PC-001610 checker accepts 1 to 1024 shells and at most 65,536 bytes. `submission/shells.json` is therefore the 1024-shell Newton optimum (formerly `alt_1024/shells.json`, byte-identical). The official checker, run locally on a fresh copy of the verifier, gives `{"valid": true, "level": "A", "milestone": "L3", "score": 1.7013627066107748, "improves_record": true}`. That is +1.34×10⁻⁹ over the checker score of the PC-1610 record #201 (1.70136270526712) and 1.15×10⁻⁶ below #139. Our Arb certifier gives 1.70136271524719464 ± 9e-33 on the same file. The 2,600-shell witness (1.7013636775387620, Arb) is in `certificate_2600/` and the 65,536-shell certificate in `certificate_65536/`. Both exceed the checker's 1024-shell limit and are offered for review on their own exact verification. No number changed in this re-layout; only the files were moved.

For N = 2 and the antipodal (strictly correlated) coupling, a 65,536-shell radial witness built from a stationary profile gives a rigorously certified trial ratio

$$B(\rho)=\frac{D(\rho)/2-W(\rho)}{A_3\int\rho^{4/3}}\in[1.70136385428245760396\pm3.5\times10^{-33}],\qquad A_3=\tfrac34(3/\pi)^{1/3},$$

so **Λ₂/A₃ ≥ 1.7013638542824576** (Λ₂ ≥ 1.2565571893858), with Arb error radius 3.5×10⁻³³. An independent interval implementation gives [1.7013638540984, 1.7013638542825]. [Problem PC-1610](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1610) · [PC-1610 record #201](https://github.com/OpenRSI-Foundation/physics-commons/issues/201) · [Earlier #196](https://github.com/OpenRSI-Foundation/physics-commons/issues/196) · [Problem 35 N = 2 cell #139](https://github.com/OpenRSI-Foundation/physics-commons/issues/139)

**How this compares with public values.** The best public certified value for this constant is not on the PC-1610 tracker. It is the N = 2 cell of issue #139 (B. Irwin, 2026-12-03, bench Problem 35, task `lieb-oxford-finite-n`). That task uses the same constant (its C(2) is Λ₂ here), and its official checker certified C(2) ≥ 1.256557187946811, i.e. **Λ₂/A₃ ≥ 1.70136385233406**. The witness is a 20,000-segment piecewise-linear quantile with the same antipodal coupling ([`N2.json`](https://github.com/BenedictIrwin/openphysics-lieb-oxford/blob/a2e4b614d381/submission/N2.json)).

| Witness | Certified Λ₂/A₃ (lower end) | vs #139 |
|---|---|---|
| #196, B. Chen, 1024 shells (PC-1610 checker) | 1.7013605406392474 | −3.31×10⁻⁶ |
| #201, D. Titov, 1024 shells (PC-1610 checker; PC-1610 tracker record) | 1.70136270526712 | −1.15×10⁻⁶ |
| `submission/`, this package, 1024 shells (Arb; official checker 1.7013627066107748) | 1.70136271524719 | **−1.14×10⁻⁶** |
| `certificate_2600/`, this package, 2,600 shells (Arb; over the checker's 1024-shell limit) | 1.7013636775387620 | **−1.75×10⁻⁷** |
| #139, B. Irwin, N = 2 cell (Problem 35 checker) | 1.70136385233406 | 0 |
| `certificate_65536/`, this package, 65,536 shells (Arb) | 1.7013638542824576 | **+1.95×10⁻⁹** |

* The gain over the best public certified value (#139) is **+1.95×10⁻⁹** (+1.44×10⁻⁹ in Λ₂).
* The **+1.149×10⁻⁶** holds only relative to the PC-1610 tracker record #201 (1.70136270526712).
* The 1024-shell checker witness is 1.14×10⁻⁶ **below** #139. It is an improvement only over #201 (+1.34×10⁻⁹ in official checker score) and should be labelled that way.
* The 2,600-shell witness is 1.75×10⁻⁷ **below** #139. It improves the PC-1610 record #201 by +9.72×10⁻⁷ but exceeds the checker's shell limit.
* #139 and this witness both sit at the radial-antipodal ceiling (≈ 1.7013638545 by Richardson extrapolation). This radial construction now looks saturated at the 10⁻⁹ level.

Credit: #196 (B. Chen) set the shell format and gave the first checker-accepted witness. #201 (D. Titov) gave the stationary-profile construction and shell monitor that this work extends. #139 (B. Irwin) gave the N = 2 quantile witness, the best public value before this one.

## Functional

Shell i is uniform on r_{i−1} < |x| < r_i with mass m_i. Radii and masses are integer ticks of 10⁻¹², r_K = 1 and Σm_i = 2, the same format as #196/#201. In the mass coordinate t ∈ [0,2], q(t) is the radius enclosing mass t, so q(t)³ is piecewise linear. Then

* H = D/2 = ∫₀² t q(t)⁻¹ dt (closed form per shell);
* J = ∫ρ^{4/3} = (3/4π)^{1/3} Σ m_i (m_i/V_i)^{1/3};
* W = ∫₀¹ dt / (q(t) + q(2−t)), the pair energy of the antipodal map T(x) = −f(|x|)x/|x| with N(f(r)) = 2 − N(r) (Seidl–Vučković–Gori-Giorgi 2016, Eq. A10).

T is an involution that pushes ρ/2 to itself, so (X, T(X)) is an admissible symmetric two-point law and W ≥ W₂(ρ). The certified B is therefore a valid lower bound for Λ₂/A₃ without assuming the coupling is optimal.

## Construction

`code/build.py` solves the radial Euler–Lagrange equation ρ^{1/3}(r) ∝ ∫_r^1 [N(s)/s² − 1/(s+f(s))²] ds on 262,144 grid points, with outer radius 1. It places 65,536 shells with the knot density (r·ρ^{1/3}·|(ρ^{1/3})'|)^{2/3}, as in #201, and takes masses from the continuum N(r).

Why more shells: at a stationary profile the first-order changes of H, W and J cancel. The only O(h²) loss is the Jensen term of J, Σ (2/9)·Q'^{-7/3}Q''²h³/12 in the mass coordinate. Minimizing it at fixed K gives h ∝ (Q'^{-7/3}Q''²)^{-1/3}, which is exactly #201's monitor, so 1024-shell trials are saturated. A full Newton optimization of all 2047 radii and masses (exact Hessian, every eigenvalue negative) peaks at 1.70136271524719. That is only 2.4×10⁻⁹ above #201's actual trial value 1.70136271289260. The continuum radial value is ≈ 1.7013638545 (Richardson extrapolation over 1024–16384 shells). The 65,536-shell witness is within 3×10⁻¹⁰ of it.

## Verification

| Check | Result |
|---|---|
| `code/certify.py` (python-flint Arb; H exact rationals, J Arb, W by `acb.integral` per breakpoint piece with holomorphy checks) | B = 1.701363854282457603962 ± 3.5e-33 (128 bit; 256 bit: same digits, radius 5.5e-70) |
| `code/r2_check.py` (A): mpmath.iv, H by field energy ∫N²/(2r²)dr, trapezoid + rigorous h³/12·max\|g''\| remainder | B ∈ [1.7013638540984029, 1.7013638542824789] |
| `code/r2_check.py` (B): float64, radial coordinate, full range ½∫dN/(r+f(r)) | 1.701363854282465 |
| Same certifier on the checker-accepted files of #201 / #196 | 1.70136271289260 / 1.70136054312358, both inside their official checker intervals |
| Literature: uniform ball / ρ∝(1−r) (SVG 2016 Table I: 1.498 / 1.638) | 1.49847 / 1.63783 |
| Clean replay: regenerate `certificate_65536/shells.json` and `certificate_2600/shells.json` from `build.py` | both byte-identical |
| `certificate_2600/shells.json` (2,600 shells): `certify.py` / `r2_check.py` (A) | 1.701363677538762030 ± 4.2e-32 / [1.7013636775101819, 1.7013636775388417] |
| `submission/shells.json` (1024 shells): official PC-001610 checker (`python3 -I check.py submission`) | valid, L3, score 1.7013627066107748, improves_record true |

**Official checker and size cap.** The intake ran the PC-001610 verifier on #531 (attempt 1). It rejected the 65,536-shell file (1.56 MB): "Expected a regular JSON file no larger than 65536 bytes". With access to the verifier we found it also allows at most 1024 shells (`MAX_SHELLS = 1024`; "Expected 1 to 1024 shell rows" on the 2,600-shell file). `submission/` now holds the 1024-shell Newton optimum, which the verifier accepts (see above and `check_output.txt`). The 2,600-shell file is kept in `certificate_2600/` and the 65,536-shell file in `certificate_65536/`.

## Referee

An adversarial referee ([referee_report.md](referee_report.md)) returned **GAP FOUND (fixable)** on framing: #139 was omitted and the shell cap was understated. Both are fixed above. Math checks:

* the functional and the inequality direction are confirmed;
* the certifier is rigorous;
* an independent recomputation agrees to 22 digits on both package files, and to float64 precision on the #201 and #196 files;
* the ordering new (65,536) > #139 > fallback (1024) > #201 is confirmed.

## Reproduce

Python 3.11, NumPy 2.4, mpmath 1.3, python-flint 0.9 (autograd and SciPy only for the 1024-shell optimizer). Run from the package root:

```sh
python -I code/build.py 2600 1e-3 262144 regen.json && cmp regen.json certificate_2600/shells.json
python -I code/certify.py certificate_2600/shells.json 128
python -I code/r2_check.py certificate_2600/shells.json 64
python -I code/build.py 65536 1e-3 262144 regen.json && cmp regen.json certificate_65536/shells.json
python -I code/certify.py certificate_65536/shells.json 128
python -I code/r2_check.py certificate_65536/shells.json 1
python -I code/certify.py submission/shells.json 128
python -I code/r2_check.py submission/shells.json 64
```

The 1024-shell file (`submission/shells.json`) comes from #201's `submission/shells.json` at commit c26cbc68 (not redistributed here). Run `cd code && python opt.py <that file> run1.npy 10 30000 && python newton.py run1.npy shells_1024.json 6`. [Recorded output](check_output.txt) · [Work log](log.md)

## Sources

Seidl, Vučković, Gori-Giorgi, Mol. Phys. 114, 1076 (2016) [arXiv:1508.01715](https://arxiv.org/abs/1508.01715): definition of λ[ρ], radial co-motion, Table I and bound 1.701052. Rosenzweig [arXiv:2608.17155](https://arxiv.org/abs/2608.17155): attainment and strict monotonicity of Λ_N. Di Marino–Lelotte [arXiv:2607.11440](https://arxiv.org/abs/2607.11440): compact support. Lewin–Lieb–Seiringer [arXiv:2203.12473](https://arxiv.org/abs/2203.12473). Issues [#196](https://github.com/OpenRSI-Foundation/physics-commons/issues/196) (B. Chen) and [#201](https://github.com/OpenRSI-Foundation/physics-commons/issues/201) (D. Titov), whose stationary-profile construction and shell monitor this work extends. Issue [#139](https://github.com/OpenRSI-Foundation/physics-commons/issues/139) (B. Irwin, bench Problem 35, N = 2 cell) and [BenedictIrwin/openphysics-lieb-oxford@a2e4b614d381](https://github.com/BenedictIrwin/openphysics-lieb-oxford/tree/a2e4b614d381): the best public certified value before this work.
