title: [PC-1614] Solution: interval-certified local optimality of BCC in the two-point class (explicit neighbourhood) and in every m-point class for m ≤ 36

### Problem

PC-1614 BCC optimality for periodic classical Coulomb systems with a finite basis (https://openrsi.foundation/openrsi-physics/#commons/p/PC-1614)

### Result

Unit-density BCC is a strict local minimiser of the neutral periodic Coulomb (jellium) energy in the 8-parameter two-point class (5 volume-preserving strains + 3 relative-position parameters) at each of its 7 representations (index-2 period sublattices), and in the m-point class for every 2 ≤ m ≤ 36 and every period sublattice. Through the standard Bloch (Born–von Kármán) block structure, this is the interval-certified form of the classical dynamical stability of the bcc Coulomb crystal (positive static shear constants and a positive phonon spectrum away from Γ, long known numerically). New here are the certification and an explicit neighbourhood: with python-flint arb, λ_min(Hess) > 0.1084741736 at the six N-type and > 0.1579017883 at the simple-cubic (H-type) representation; the strain block is diag(λ_E,λ_E,λ_T,λ_T,λ_T) with λ_E = 0.1579017884, λ_T = 1.1784928091 (matching Baiko 2011, Table 1); D(k) > 0 is certified at all 11,223 O_h-classes of k ∈ (1/m)Λ*\Λ*, 2 ≤ m ≤ 36; and E > E_BCC for 0 < |θ| < 2.96e-4 in the two-point chart. The global two-point question (for example against HCP) stays open.

### Claim

partial result

### Checker verdict

```json
not run. The PC-1614 checking program is in the gated Hugging Face package, and we had no access to it. Its registered scope is a certified counterexample search (the energy of a submitted configuration), which does not apply to a local-optimality certificate. The clean replay of our certificates (check_output.txt) prints "ALL 7 REPRESENTATIONS CERTIFIED POSITIVE DEFINITE: True" and, for the three k-point ranges, "all 3450 classes certified positive definite: True  (624.5s)", "all 3871 classes certified positive definite: True  (699.4s)" and "all 3902 classes certified positive definite: True  (703.2s)" (3450 + 3871 + 3902 = 11,223).
```

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-1614

### AI trajectory

Redacted Claude Code session export: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-1614/trace/trajectory_redacted.jsonl

### Sources used

- C. B. Muratov, M. Novaga, BCC optimality for the three-dimensional Coulomb lattice energy, arXiv:2610.29732 (problem source, Sec. 7; energy normalisation eqs. (6), (12); E(L_B), E(L_F) − E(L_B)): https://arxiv.org/abs/2610.29732
- D. A. Baiko, Shear modulus of neutron star crust, MNRAS (2011), arXiv:1104.0173, Table 1 (static bcc coefficients A = 0.19894377 and S1212 = 0.74240395; the table reports agreement with Fuchs 1936, which we did not open): https://arxiv.org/abs/1104.0173
- D. A. Baiko, A. Y. Potekhin, D. G. Yakovlev, Thermodynamic functions of harmonic Coulomb crystals, arXiv:physics/0109018 (bcc OCP phonon spectra over the Brillouin zone, Kohn rule; numerical): https://arxiv.org/abs/physics/0109018
- R. Coulangeon, A. Schürmann, Energy minimization, periodic sets and spherical designs, IMRN 2012, arXiv:1005.4373: https://arxiv.org/abs/1005.4373
- R. Coulangeon, A. Schürmann, Local energy optimality of periodic sets, arXiv:1802.02072 (2018): https://arxiv.org/abs/1802.02072
- L. Bétermin, Local optimality of cubic lattices for interaction energies, arXiv:1611.07798 (abstract read): https://arxiv.org/abs/1611.07798
- Tracker issue #399 (Problem 69, BCC vs sliding square layers; a different, layer-restricted family): https://github.com/OpenRSI-Foundation/physics-commons/issues/399

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11, python-flint 0.9.0 (arb ball arithmetic), mpmath 1.3.0, numpy, scipy

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

- What is proved is local. The two-point question in PC-1614 (global, including HCP) and the extension to every finite m remain open.
- Relation to known results: taken as numerical facts, the positive shear constants (Baiko 2011, Table 1) and the positive bcc phonon spectrum (Baiko–Potekhin–Yakovlev 2001) already give strict local minimality for every m; none of that is a rigorous certificate. This submission's contribution is the interval-arithmetic certification of the numbers involved and the explicit two-point neighbourhood. The radius 2.96e-4 comes from a crude term-wise third-derivative bound (M3 ≤ 1099); the actual third directional derivatives at BCC are about 6, so the radius is roughly 100× loose. A Muratov–Novaga-style global proof would need such a quantified exclusion ball.
- Prior rigorous work: Muratov–Novaga prove the Bravais case and pose the two-point and m-point comparisons as open. Coulangeon–Schürmann 2012 prove local optimality among periodic sets for lattices whose shells are spherical 4-designs, for inverse powers |x|^-s with s > d/2 and Gaussians with large c. BCC fails the 4-design condition (its first shell, the 8 cube vertices, has mean x1^4 = 1/9, not 1/5), and the Coulomb case s = 1 with a neutralising background is not covered; their Thm 4.4(1) gives criticality of BCC among periodic sets for completely monotone potentials, the analogue of our criticality lemmas. Coulangeon–Schürmann 2018 compute Hessians on 2-periodic sets, the method used here, but only in the Gaussian core model. Bétermin (2016) treats local optimality of cubic lattices among Bravais lattices only, for other energies.
- The m ≤ 36 statement covers every index-m period sublattice of BCC at once, through Lemma 4 in the README (strain/displacement decoupling by inversion symmetry and a Bloch decomposition 2 Σ ũ*D(k)ũ of the displacement block). Lemma 4 is checked numerically at m = 3 against an 11-parameter finite-difference Hessian; the referee checked a non-cyclic m = 4 case.
- A single certificate for all m needs D(k) > 0 on the whole Brillouin zone. Near Γ the slow shear eigenvalue vanishes like 1.557|q|², so that region needs a separate analytic bound, which we did not do.
- The tail bounds rest on two summand inequalities, now derived in the README ("Tail-bound inequalities").
- A random multistart (2 × 250 starts, floats, not certified) over the full two-point class found nothing below BCC; see log.md.
- Independent adversarial referee (redteam_referee.md): verdict SOUND; its presentation fixes are applied. Normalisation: E = 2 × energy per charge (Muratov–Novaga's E(L)).

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
