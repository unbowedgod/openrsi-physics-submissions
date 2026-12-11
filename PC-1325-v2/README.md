# PC-1325 (v2): a stronger certified lower bound on the 3D spherical-window variance coefficient

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/518

**Result.** Every stationary point process in R^3 of unit intensity with finite second moments of local counts and
finite radius-averaged spherical-window variance coefficient B satisfies

    B >= L = 0.803113971505511296472108834286... (arb enclosure radius 3.01e-31),  so  B > 0.80311397.

This is a degree-60 certificate. It replaces v1 of this package (degree 30, L = 0.8012372123316031..., kept here as a backup:
`submission/certificate_J30.json`, `check_output_J30.txt`, `r2_output_J30.txt`). The tracker record is #327's
certified degree-15 bound L = 0.8000524872176701 (shown as 0.80005). This bound is 3.0615e-3 above it; v1 was 1.1847e-3 above it.
#327 certifies the upper bound B_BCC < 0.80865104 (its output shows 0.8086510306001764). That is an upper bound, not
the exact value. The independent value is B_BCC = 0.808651027571879 (an Ewald sum in `r2_check.py`, and Jacobi theta
functions in `referee_check.py`, agree). Against the certified upper bound, L / B_BCC > L / 0.80865104 = 0.9931527 > 0.99315.
So any stationary pattern improves on BCC by less than **0.685%** (v1: 0.917%, #327: 1.064%). Whether BCC is the
minimiser remains open.

**Credit.** This is #327's dual bound (K. Liu), taken to degree 60 with a high-precision interior-point LP. The
lower-bound principle, the test-function family, the closed forms for H_n and M_n, and the certified BCC upper bound are
all #327's. New here are only the degree, the extended-precision LP and the cutting-plane loop that make degree 60
certifiable. The maintainers begin expert review of #327's proof on 2026-12-12. This result uses the same bound
principle, so any flaw found there would carry over to it.

**Method.** The lower-bound principle and the test-function family are those of #327 (`proof.md` there, eqs. (4) and
(6)-(12)): f(ar) = (pi a/(3r)) sum_l c_l H_{2l}(r), fhat(k) = 8 pi^2 k^-4 F(sinc^2(a k)), F(u) = sum c_l u^l, and
B >= f(0) - int f = pi a A - (8 pi^2 a^4/9) C. New in v2:
1. F is a free degree-60 Bernstein polynomial (beta_{J-1} = beta_J = 0, i.e. F(1) = F'(1) = 0). v1 had to force
   the top monomial coefficients to be >= 0, which cost about 4e-4 in the bound.
2. The LP is solved in extended precision: a Mehrotra predictor-corrector interior-point method on python-flint
   `arb_mat` (640-900 bits), with the real-space rows H_{2l}(r) evaluated in arb at 12J+300 bits. In double
   precision the real-space rows cancel by many orders of magnitude (monomial coefficients reach 1e17 at J=40),
   which is what stopped v1 at degree 30.
3. A cutting-plane loop with exact checks: the LP solution is rounded to the 2^-200 grid, G = sum c_l H_{2l} is
   built exactly on each piece, negative stretches are found by exact Bernstein bisection and added as rows, and
   for any dyadic interval where the Bernstein test stays undecided the LP gets the linear constraint "all
   Bernstein coefficients of G on that interval >= 0" (the certifier's own pass criterion).

**Certificate** (`submission/certificate.json`): J = 60, D = 120, a = 29/125, and the 61 Bernstein coefficients of F as
exact rationals. Checked by the same `submission/certify.py` as v1, byte-identical (SHA-256 fcef1946...). The checks
use python-flint fmpq and Python integers. arb is used only for the final number, where pi and the exact rationals a,
A and C are enclosed in 256-bit balls:
- F(1) = F'(1) = 0, and all 121 degree-120 Bernstein coefficients of F are <= 1, so fhat <= 8 pi^2/k^4. The largest
  is beta_0 = F(0) = 1 - 2.41e-35, at k = 0. The "1.0" in `check_output.txt` is float rounding of that value.
- G(r) = sum c_l H_{2l}(r) >= 0 on every piece [2m, 2m+2], m = 0..59. The certifier computes 266 Bernstein
  polynomials. The 163 accepted leaves have all coefficients nonnegative. The other 103 had a negative coefficient
  and were bisected; 17 of the 60 pieces needed bisection, at most 10 levels deep. Hence f >= 0. f vanishes for r >= 2Ja.
- A = 1.469726810724..., C = 10.548498427311..., L as above. Full output: `check_output.txt`.

**Independent check (R2, `submission/r2_check.py`, unchanged, `r2_output.txt`).** mpmath only, Fourier side; it does
not use the real-space formulas. On the new certificate: L from the Fourier side = 0.8031139715055113; F sampled on
20,001 points has max 1.0; f(r) from numerical Fourier inversion agrees with the closed form to
<= 4.4e-09 (quadrature level); B_BCC by an Ewald sum = 0.8086510275718787.

**Referee.** v1 (degree 30) had an independent referee: verdict SOUND, with wording fixes only
(`referee_report.md`; those fixes are applied here). v2 is checked by the byte-identical `certify.py`. The referee's
own checker, which uses sympy and Fractions with exact root isolation and no python-flint, was rerun on the degree-60
certificate. It was adapted only for the degree (`submission/referee_check.py`; output in `referee_recheck_output.txt`).
Result: PASS. 1 - F has no roots on [0, 1], and all 60 real-space pieces are nonnegative; the only zeros are at
r = 0 and r = 120. L = 0.80311397150551129647... matches. The degree-60 certificate itself has no separate referee report.

**Reproduce**
```
cd submission
python -I certify.py certificate.json        # exact replay; output in ../check_output.txt
python -I r2_check.py certificate.json       # numerical red-team, several minutes; ../r2_output.txt
python -I referee_check.py certificate.json   # v1 referee's independent checker, ~7 min; ../referee_recheck_output.txt
python -I certify.py certificate_J30.json    # v1 backup certificate (degree 30)
python run3.py 60 120 <a0> 1e-8 8 <data bits> <tag> 3 1e-30 <ipm bits>   # search that produced the certificate
```
Requirements: Python 3.10+, python-flint 0.9 (certify.py, search); mpmath (r2_check.py); sympy, mpmath and numpy
(referee_check.py). The v1 search scripts (lp2.py, adapt3.py, ...) also need numpy and scipy.

**Sources used**
- Tracker issue #327 (K. Liu): https://github.com/OpenRSI-Foundation/physics-commons/issues/327 and its materials
  https://github.com/KangqiaoLiu/physics-commons-solutions/tree/f58bd2067912df64a495191e2b4735f9292d8116/PC-1325
  (`proof.md`, `higher_degree_results.json`, `log.md`). The lower-bound principle, the test-function family,
  formulas (9)-(11) and the certified BCC upper bound are theirs.
- Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-1325
- References cited by #327 that underpin eq. (2): Torquato and Stillinger, Phys. Rev. E 68, 041113 (2003);
  Torquato, arXiv:1801.06924; Bjorklund and Bylehn, Math. Ann. (2026). The solver read only #327's summaries of
  these. The v1 referee opened Torquato-Stillinger, Torquato 2018 and Bjorklund-Bylehn (arXiv:2405.12737) and checked
  the chain of inequalities (`referee_report.md`, section 1).

**Limits.** The result is a lower bound on the infimum, not a solution. Degrees above 60 were not tried. The best such bound is still below
B_BCC. It rests on #327's bound principle, which the maintainers begin reviewing on 2026-12-12.
