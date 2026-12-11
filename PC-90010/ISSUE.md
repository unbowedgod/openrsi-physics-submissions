TITLE: [PC-90010] Solution: independent derivation of the Kondo Fermi-liquid counting rates and a leading-order coherent-TUR threshold y_c = 0.43616 uniform in V/T (extends #419)

### Problem

PC-90010 Validity of the coherent-transport thermodynamic uncertainty relation in the universal Kondo crossover (https://openrsi.foundation/openrsi-physics/#commons/p/PC-90010)

### Result

This extends accepted issue #419 (https://github.com/OpenRSI-Foundation/physics-commons/issues/419, Jacob Damböck) from fixed V/T to a statement uniform in V/T, at leading Fermi-liquid order. With A = V/T and y = T/T_K, the leading-order ratio Q_K^LO = (sinh z / z)[1 + pi^2 y^2 g(A)], z = A/2 (g as in #419), satisfies Q_K^LO > 1 for every A > 0 if and only if y <= y_c = 2/(pi sqrt(12 - pi^2)) = 0.4361641786. This is the y at which the leading-order 1 + 2 C_4/C_2 vanishes. The backscattering rates D_1 = (a1^2+phi1^2) V (V^2 + 4 pi^2 T^2)/(12 pi) and D_2 = phi1^2 V (V^2 + pi^2 T^2)/(6 pi) are derived from the Nozieres Fermi-liquid Hamiltonian instead of being fitted to the current, and the resulting noise equals the Mora-Leyronas-Regnault SU(2) noise identically (S = S_MLR/2). At general Wilson ratio r = phi1/a1, C_4/C_2 = pi^2 (pi^2 - 12)(1 + 5 r^2)(T/E)^2/48 + o(T^2), E = pi/(4 a1), which is negative for every r (-2.62827022 y^2 at r = 1, as in #419).

### Claim

partial result

### Checker verdict

no checking program for this problem. The package's own script reports 29 of 29 checks passed (re-run on 2026-12-11, about 90 s).

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-90010

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-90010/trace

### Sources used

- Problem proposal, issue #299: https://github.com/OpenRSI-Foundation/physics-commons/issues/299
- Accepted prior solution, issue #419, and its proof.md at the pinned commit: https://github.com/OpenRSI-Foundation/physics-commons/issues/419 , https://github.com/misterjac/physics-commons-pc90010/blob/8233740ad63b3f02c1d860141902429ce7cfb083/proof.md
- C. Mora, X. Leyronas, N. Regnault, PRL 100, 036604 (2008), arXiv:0709.2089 (v3); Erratum PRL 102, 139902 (2009): https://arxiv.org/abs/0709.2089 , https://doi.org/10.1103/PhysRevLett.102.139902
- C. Mora, C. P. Moca, J. von Delft, G. Zarand, Fermi-liquid theory for the single-impurity Anderson model, arXiv:1409.3451: https://arxiv.org/abs/1409.3451
- A. O. Gogolin, A. Komnik, Full counting statistics for the Kondo dot in the unitary limit, arXiv:cond-mat/0604287 (abstract only): https://arxiv.org/abs/cond-mat/0604287
- E. Svensson, master's thesis, Lund (2025), Sec. 3.4: https://lup.lub.lu.se/student-papers/record/9205119/file/9205133.pdf

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11, SymPy 1.14, mpmath (exact simplification, quadrature, interval arithmetic)

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

- Prior work: the counting framework, g(A), the coefficient -2.62827022 and the certified bracket 3.00846356 < A_* < 3.00846358 are due to #419. #419 also remarks that extrapolating its C_4/C_2 coefficient to the -1/2 threshold leaves the controlled expansion. What is new here is the independent derivation of the rates, the general-r C_4/C_2, the exact identity with the full MLR noise, and the threshold statement uniform in A.
- Limits: everything is leading order in T/T_K. y_c = 0.436 lies outside Fermi-liquid control, and the O(y^4) terms are unknown. Uniformity in A is a property of the truncated function; the expansion needs V/T_K = A y small, so large A at fixed y is also outside control. No violation is claimed, and the bound Q_K >= 1 is neither proved nor refuted at any finite (x, y). The problem remains open.
- Rigor of the threshold: the series bound on (0, 0.3] has no tail bound (four coefficients; the series in A has radius pi). H > 0 on [0.3, A_*] is certified by interval arithmetic. Positivity of g for A >= A_* is not among the 29 checks; the script certifies only the sign change in the bracket. It was checked separately on a grid and analytically for A >= 20.
- The general-r results use E = pi/(4 a1), which equals 1/(4 chi_s) only when chi_c = 0.
- The factor 1/2 between S and S_MLR is a convention (S here is the variance rate; MLR define noise as twice the variance rate).

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
