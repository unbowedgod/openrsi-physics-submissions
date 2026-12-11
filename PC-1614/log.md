# PC-1614 work log (BCC local optimality in the two-point class)

Times in ET. Machine: shared "<host>" PC, jobs capped at 3 cores / 2 GB.

## 2026-12-11 setup
- Read join.txt (steps 2-5 only; step 6 never done here).
- Read work/TRACTABLE-FOLLOWUP/ranking.md: PC-1614 ranked 3 (P 0.4, V 2): "certified local optimality of BCC (and a global multistart) inside the 8-parameter two-point-basis class".
- Catalog entry PC-1614 re-fetched (status open, E1, verification "checker", scope: certified counterexample search via exact periodic Coulomb energy). Posed in arXiv:2610.29732.
- Tracker search "1614" (public API): 1 hit, #399 "[Problem 69] Solution: BCC cannot be improved by sliding square layers of any stacking period" (open, 2026-12-09). That is a different problem number (Problem 69); read it for overlap.
- Source opened: arXiv:2610.29732 (Muratov-Novaga, "BCC optimality for the three-dimensional Coulomb lattice energy"). Sec. 7 "More general periodic crystals" poses the question: periodic sets U_{j=1..m}(L+a_j), m >= 2; for m = 2, 5 lattice-shape + 3 relative-position parameters; "Proving the corresponding comparison uniformly for two-point ... bases would be an important intermediate step". Energy normalisation from their eq. (6),(12): E(L) = -3 + sum' erfc(sqrt(pi)|p|)/|p| + (1/pi) sum'_{q in L*} exp(-pi q^2)/q^2 (covolume 1), E(L_B) ~ -2.888461503.
- Checker package (HF dataset OpenPhysics-Bench/physics-commons-tasks, tasks/PC-001614) is gated; `hf auth whoami` says not logged in, so the checker could not be run locally. Its scope is a counterexample search (energy of a submitted configuration), which does not apply to a local-optimality certificate.
- PC-1325 (submissions/PC-1325) is a different functional (number-variance coefficient B of point processes), not the Coulomb energy. Nothing reused from it.

## Setup of the functional (m = 2)
Density 1, cell lattice L of covolume 2, points {0, a}. Energy per charge, normalised like E(L) above (sum over the other charges):
  E(L,a) = -3 + sum'_{p in L} f(|p|) + sum_{p in L} f(|p+a|) + (1/(2 pi)) sum_{q in L* \ 0} (1 + cos(2 pi q.a)) g(|q|),
  f(r) = erfc(sqrt(pi) r)/r,  g(q) = exp(-pi q^2)/q^2  (Ewald, alpha = sqrt(pi)).
Chart near BCC: L = exp(eps) L0, eps symmetric traceless (5 params t, Frobenius-orthonormal basis E1..E5), a = exp(eps) a0 + u (3 params). L0 = an index-2 sublattice of BCC, a0 in BCC \ L0. 7 such L0 (H-type: 1 = simple cubic; N-type: 6).
Symmetry facts used (checked numerically too): E(L, a0(L)+u) is even in u (x -> -x maps the set to itself up to translation since 2 a0 in L), so the t-u block vanishes; gradient at BCC is 0 (cubic symmetry + evenness).

## R1 (python-flint arb, 256 bits, R_cut = 6.5, analytic second derivatives) -- r1_hessian.py, r1_output.txt
Command: `python -I r1_hessian.py 6.5 256` (65 s). Tail bound per entry 2.98e-48 (counting bound (2 rho/h+1)^3, summand bound 100 rho^4 exp(-pi rho^2)).
- E(BCC) = -2.888461503053940127... (paper: -2.888461503). OK.
- Gradient: every entry is a ball containing 0 of radius 3e-48. Mixed strain/displacement block: all entries |.| <= 3e-48.
- Strain block (same for all 7 representations): diag(lambda_E, lambda_E, lambda_T, lambda_T, lambda_T) with lambda_E = 0.157901788385525, lambda_T = 1.178492809100290 (E_g and T_2g of the cubic group).
- Displacement block H_uu = D(k0)/2 (D = OCP dynamical matrix at the zone-boundary k0): tr H_uu = 2 pi (Kohn sum rule) in every case.
  - H-type (simple-cubic period lattice): H_uu = (2 pi/3) I = 2.094395102393196 I.
  - N-type (6 lattices): eigenvalues 0.108474173637, 0.756000760217, 5.418710373326.
- Interval LDL^T: all pivots > 0 for all 7 Hessians (8x8). Certified lambda_min > 0.157901788385 (H) and > 0.108474173636 (N).
- Cross-check with literature-style shear constants: (C11-C12)/2 = lambda_E/4 = 0.039475 and C44 = lambda_T/4 = 0.294623 in units e^2 n^(4/3); times r_s = (3/(4 pi))^(1/3) = 0.62035 gives 0.02449 and 0.18277 in units n e^2/a (a = Wigner-Seitz radius). These are the classic bcc Coulomb-crystal values 0.0245 and 0.1827 that I remember from Fuchs/Ogata-Ichimaru; NOT yet checked against an opened source.

## R2 (independent; mpmath 40 digits) -- r2_check.py, r2_out_{a,b,c}.txt, compare_r1_r2.py
- Different code path: general m-point Ewald energy with |S(k)|^2, alpha = 1.2 (not sqrt(pi)), basis-matrix enumeration, period bases found by integer search, Hessian by central finite differences of the energy (h = 1e-9), plus the textbook OCP dynamical matrix D(k) (alpha = 1) at each k0.
- Commands: `python -I r2_check.py H,N1`, `... N2,N3,N4`, `... N5,N6` (3 processes, ~25 min).
- E(BCC) identical to 30 digits with R1. FD Hessian eigenvalues identical to R1 (12+ digits shown). D(k0)/2 equals H_uu (difference <= 1e-40 after float rounding).
- compare_r1_r2.py (float version): max |H_R1 - H_R2| <= 1.8e-22 over all 64 entries x 7 representations. (R1 now also stores 30-digit entries; R3 compares at that precision.)

## Literature cross-check of the strain block (opened sources)
- Baiko, "Shear modulus of neutron star crust", arXiv:1104.0173, Table 1 (static bcc lattice, units n Z^2 e^2/(2 a_l), n a_l^3 = 2): A = -P + S1111 - S1122 = 0.19894377, S1212 = 0.74240395 (agree with Fuchs 1936 per the paper).
  Ours: lambda_E/2 = 0.0789508942 = 0.19894377 x 2^(-4/3) (= C11 - C12), lambda_T/4 = 0.2946232023 = 0.74240395 x 2^(-4/3) (= C44). Match to all printed digits. So my "0.0245 / 0.1827" memory is replaced by this opened source.
- Baiko-Potekhin-Yakovlev, "Thermodynamic functions of harmonic Coulomb crystals", arXiv:physics/0109018: computes bcc/fcc/hcp OCP phonon spectra and frequency moments (Kohn rule <(w/wp)^2> = 1/3, which is our tr D = 4 pi). Numerical, no certificate.
- Betermin, "Local optimality of cubic lattices for interaction energies", arXiv:1611.07798 (search hit, abstract only): local optimality among Bravais lattices; not the two-point class.
- No source found that certifies local optimality of BCC among non-Bravais periodic configurations.

## Explicit neighbourhood for m = 2 -- r1_radius.py, r1_radius_output.txt
- Third-derivative bound on the ball |theta| <= 0.005 (term-wise bounds, Cauchy-Schwarz in the direction): M3 <= 1079.6 (H-type), 1099.0 (N-type).
- With mu = 0.108474173636: 3 mu/M3 >= 2.96e-4. So E > E_BCC for 0 < |theta| < 2.96e-4 in the chart, every representation (mu for the H-type is larger, 0.1579; the N value is used for both, conservative).
- The bound is crude (reciprocal terms with small |q0| dominate: ~217 per point at |q0| = 0.561); the radius is explicit but small.

## Extension to every m <= 36 -- allm/kpoints_certify.py
Theory: for an m-point configuration near BCC (period lattice L0 of index m in Lambda), chart (strain t; u_2..u_m with u_1 = 0): gradient 0, strain/displacement block 0 (each site is an inversion centre of every strained BCC), strain block = Bravais one (R1), displacement block = Bloch sum over k in L0*/Lambda* \ 0 of D(k). So BCC is a strict local minimiser in every period-m representation iff D(k) > 0 for all k in (1/m)Lambda* \ Lambda*.
- Float exploration (allm/explore.py, not certified): H and P points D = (4 pi/3) I; N: 0.21695, 1.51200, 10.83742; on a 1/60 grid of the wedge, min lambda_min/|q|^2 = 0.6888 at N, and 1.557 along [110] near Gamma (= 4 pi^2 (C11-C12)/2, the slow shear wave).
- Certified (arb 128 bits, R_cut 5.0, entry error <= 8e-26, interval LDL^T of each 3x3 D(k) and of D(k) - mu I):
  - m = 2..26: 3450 O_h classes, all positive definite (668 s). Smallest eigenvalue 0.0028942 at k = (1/52,1/52,0) (m = 26).
  - m = 27..32: 3871 classes, all positive definite (732 s). Smallest 0.0019130 at k = (1/64,1/64,0).
  - m = 33..36: running.
- A certificate for all m at once needs the whole Brillouin zone including a neighbourhood of Gamma, where the slow transverse eigenvalue vanishes like 1.557|q|^2 next to the plasma mode. Not attempted to completion (see the analysis in the README "What is not proved").

## Multistart (float evidence, not certified) -- multistart/multistart.py
- Energy check: BCC 0, FCC +1.79384e-4 (= paper's E(L_F) - E(L_B)), ideal HCP +2.938e-4.
- Running 2 x 250 random starts (Nelder-Mead then BFGS), seeds 1 and 2.
- m = 33..36: 3902 classes, all positive definite (646 s). Smallest eigenvalue 0.0015122 at k = (1/72,1/72,0) (m = 36).
- Total: 11,223 O_h classes for 2 <= m <= 36, all certified (commands: `python -I kpoints_certify.py 26 5.0 128 2`, `... 32 5.0 128 27`, `... 36 5.0 128 33`).
- Checked by exact rational k in the irreducible wedge {kx >= ky >= kz >= 0, kx + ky <= 1/2} (integer units); each class is counted once at its smallest m.

## R2 check of Lemma 4 at m = 3 -- r2_m3_check.py, r2_m3_output.txt
- Period lattice {x in Lambda: x1/s = 0 mod 3} (basis (3,1,1),(0,2,0),(0,0,2) times s), points j s(1,1,1), j = 0,1,2; 11-parameter chart, FD Hessian at 30 digits (h = 1e-8), alpha = 1.2.
- max |H_uu(FD) - 2 Re sum_k J_k* D(k) J_k| = 7.9e-14 (FD round-off level); max |H_tu| = 1.2e-14; strain block eigenvalues 0.1579017883854 (x2), 1.1784928091 (x3) as for m = 1, 2; D((1/3,0,0)) eigenvalues 2.886293994969 (x2), 6.793782624421, the same as the k-point certificate.

## Package
- submissions/PC-1614/ with README.md (result, lemmas, certificates), issue_draft.md (credit-consent boxes unticked), submission/ (all scripts and outputs), trace/ (placeholder for the redacted session export).
- R3 clean replay started in a fresh scratch directory from the submission/ copies.

## Multistart result (float, not certified) -- multistart/ms_{1,2}.json, ms_summary.txt
- Commands: `python -I multistart.py 250 1`, `python -I multistart.py 250 2` (Nelder-Mead then BFGS, random upper-triangular bases rescaled to covolume 2, random a); ~29 min each.
- 500 local minimisations. None below BCC: the lowest excess is -4.4e-16 (float noise); 0 runs below -1e-12.
- Final excess over BCC: |dE| < 1e-12 (BCC): 90; 1e-12..1e-5 (stopped near BCC): 10; 1e-5..1.7e-4: 7; FCC level (1.7e-4..1.9e-4): 90; 1.9e-4..1e-3 (HCP-like and others): 80; 1e-3..1e-2: 83; >= 1e-2 (poor starts): 140.
- Weak evidence only: a 9-parameter Nelder-Mead/BFGS multistart, float Ewald with cut-off 4.2.

## R3 clean replay (fresh scratch directory, files copied from submission/)
- r1_hessian.py 6.5 256: identical output, "ALL 7 REPRESENTATIONS CERTIFIED POSITIVE DEFINITE: True"; now also stores 30-digit entries.
- r1_radius.py 0.005 0.108474173636: identical (M3 <= 1079.6152 / 1099.0016; radius 2.96e-4).
- compare_r1_r2.py at 30 digits: max |H_R1 - H_R2(FD)| = 3.9e-18 (FD truncation level h^2 = 1e-18); max |H_uu,R1 - D(k0)/2| = 4.3e-22 (string precision of R2's output).
- kpoints_certify.py, three ranges: identical (3450 + 3871 + 3902 = 11,223 classes, all certified; same smallest eigenvalues). Full output in check_output.txt.

## Verdict
SUBMISSION READY (partial result, local). Proved with interval arithmetic:
- m = 2: BCC is a strict local minimiser at all 7 representations, with Hessian lambda_min > 0.10847 (N) and > 0.15790 (H); explicit radius 2.96e-4 in the chart.
- 2 <= m <= 36: BCC is a strict local minimiser for every period sublattice (11,223 k-classes).
Not proved: the global two-point comparison (HCP etc.), m > 36, and all m at once (full Brillouin zone near Gamma).
Package: submissions/PC-1614/. Nothing posted anywhere (join.txt step 6 not done).

## Referee fixes and release (2026-12-11, ET)
- Independent red-team referee (redteam_referee.md, copied into the package): verdict SOUND, no soundness gap; seven presentation fixes.
- Applied (README.md and issue_draft.md): (1) novelty reframed as the interval-certified form of the classical dynamical stability of the bcc Coulomb crystal, new parts = certification + explicit two-point neighbourhood (radius 2.96e-4, about 100x loose); (2) the two tail-bound summand inequalities derived in README "Tail-bound inequalities" (no certified script edited: r1_hessian.py, r1_radius.py and kpoints_certify.py are byte-identical to the replayed versions); (3) Coulangeon-Schurmann 2012/2018 cited, with why they do not apply (4-design condition fails for BCC; s = 1 jellium not covered; 2018 is Gaussian core only), and Betermin; (4) "Fuchs/Baiko" replaced by Baiko 2011 Table 1 (Fuchs not opened), with Baiko's coefficient names A and S1212; (5) the checker-verdict line now quotes real lines of check_output.txt; (6) factor 2 in the Bloch form (README Lemma 4; the kpoints_certify.py docstring is left unchanged); (7) optional radius sharpening not done.
- Correction to the referee report: A * 2^(-4/3) = 0.0789508874 (not 0.0789508939); agreement with lambda_E/2 = 0.0789508942 is 7 significant digits.
- Redacted session export added under trace/; SHA256SUMS regenerated.
