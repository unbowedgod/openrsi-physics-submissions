title: [PC-2452] Solution: Fixed points of the mass-preserving map T for spherical polytropes with 1/2 <= k <= 3.47 (interval-certified) and an exact flat-disk fixed point (Kalnajs ansatz, incl. rotating L_z-dependent versions)

### Problem

PC-2452 Existence of fixed points for the mass-renormalized iteration map in Vlasov-Poisson and Einstein-Vlasov systems (https://openrsi.foundation/openrsi-physics/#commons/p/PC-2452)

### Result

(A) Spherical, the exact setting of arXiv:2412.01544 (M = R = 1, E0 = -1, Phi = (E0-E)_+^k, set D). T has a fixed point in D for every k in [-1/2, 3.47] and for k = 3.48 and 3.49. This extends Thm 5.2 (-1 < k < 1/2) to every k in [1/2, 3.47]. The fixed point is the Lane-Emden polytrope of index n = k+3/2, rescaled to radius 1 and mass 1 (Lemma 1). Its first zero and boundary mass are enclosed with interval arithmetic for a contiguous cover of n in [1, 4.97].
(B) Flat axisymmetric Newtonian disk (planar density, 3D kernel, L = L_z). For any M > 0 and E0 < 0, the ansatz Phi = (E0-E)_+^(-1/2) (1+g(L_z)), with g odd and |g| <= 1, gives an exact fixed point Sigma* = sigma0 sqrt(1-r^2/R^2), where R = 3 pi M/(8|E0|) and sigma0 = 32 E0^2/(3 pi^3 M). It is continuous, compactly supported and radial. g = 0 is the isotropic Kalnajs/Maclaurin disk; g = sign(L_z) is a fully co-rotating, L_z-dependent disk.

### Claim

partial result

### Checker verdict

```json
not run. The scoped Lean milestone (the disk of arXiv:1406.7163 Fig. 1, k=0, l=1, Q=2) is NOT addressed by this submission. The gated task package could not be downloaded (no Hugging Face token). check_output.txt holds our own certified replay (last line {"valid": true, ...}).
```

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-2452

### AI trajectory

Redacted Claude Code session export: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-2452/trace/trajectory_redacted.jsonl

### Sources used

- Andreasson, Kunze, Rein, arXiv:2412.01544 (Nonlinear Anal. RWA 88 (2026) 104467): https://arxiv.org/abs/2412.01544
- Andreasson, Rein, arXiv:1406.7163 (MNRAS 446 (2015) 3932): https://arxiv.org/abs/1406.7163
- NIST DLMF 10.22.19 and 10.22.56: https://dlmf.nist.gov/10.22
- Ames, Andreasson, arXiv:2310.00776 (cited only as the catalog's "posed" source; not used in the proofs)

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; python-flint 0.9.0 (arb ball arithmetic), mpmath 1.4.1 (mpmath.iv interval arithmetic and high-precision quadrature), numpy

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

- Context. Neither family is a new steady state: polytropes with n < 5 and the Kalnajs disk are classical. arXiv:1406.7163, Remark (a), names the Kalnajs ansatz and notes it is increasing in E, i.e. likely unstable. The contribution is that these are fixed points of the exact map T, with its normalization and in the paper's function space. For (A) we add a self-contained computer-assisted proof that replaces the Darbo argument, which stops at k < 1/2. For (B) we add an exact answer to the literal flat-disk clause, including L_z-dependent rotating versions.
- Prior work. That the regular Lane-Emden solution has a finite first zero for 0 <= n < 5 is a classical result (standard in stellar-structure texts; we did not open a source for it, so we do not rely on it). Combined with Lemma 1 it would give (A) analytically for every k in (-1, 7/2). Our certified computation is an independent, self-contained proof with explicit enclosures of the first zero and boundary mass, and we claim only the computed range.
- For k >= 3/2, T is not defined on all of D, because the amplitude bound of 2412.01544 fails. It is well defined at the fixed point.
- Methods. R1 is an interval Taylor/QR-Lohner integrator in arb, with the index n as an interval parameter; the start is from a contraction lemma and the end from an explicit lemma. R2 is an independent red team: a monotone-operator enclosure in mpmath.iv, plus a literal application of the paper's T by quadrature, plus the disk potential by a 2D polar quadrature without elliptic integrals. R3 is a clean replay.
- R2 rigorously re-certifies the points n = 1, ..., 4 in steps of 1/2 and the continuum n in [2, 3] (k in [1/2, 3/2]). n in (3, 4.97], apart from those points, rests on R1 alone.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
