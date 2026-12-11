# P73 work log (exposure floor, global bit-flipped CCZ, perfect blockade)

## 2026-12-10 setup and reading
- Read join.txt (steps 2-5 only; nothing posted). Catalog entry Problem 73: status partial; D21 reached the 7/2
  milestone (~3.503, exact SOS certificate). Package on HF is gated (no token); checker NOT obtained.
- Issue #61 (R. Pinho): analytic comparison 2.948465801415 from Zhao et al.'s two-atom floor + third-sector overlap.
- Issue #288 (D. Titov): stationary SOS certificate, lower bound B = 31060611855295/8796093022208 > 3.53118
  (143 Gram blocks), checker L4/100. Public materials read: README.md, proof.md, log.md, search/numerical_run.txt.
  Model taken from proof.md Sec.1: sectors k=1..3, dg_k = -(sqrt k/2) conj(u) X_k, dX_k = (sqrt k/2) u g_k,
  |u|<=1, cost c = (3|X1|^2+3|X2|^2+|X3|^2)/8, target g(T)=(z,-z^2,z^3), X(T)=0.
- Problem 101 (related): Titov #291 closes the CZ duration gap to <8e-5 by SOS lower bound + interval
  Newton/contraction proof that an exact 4096-step pulse exists (proof-upper.md read). Same method usable here
  for an UPPER bound on minimum exposure.
- Locher et al. arXiv:2512.00843v2 (HTML opened): Table 2 T_R-optimal CCZ-bar pulse, 10-parameter ansatz,
  Omega0 T = 12.73, Omega0 T_R = 3.947, 1-F = 1e-7 (optimised with decay). Their CZ T_R-optimal is 2.936 vs
  Zhao's exact floor 2.9313 -> for 2 atoms numerics nearly touch the floor; for 3 atoms gap 3.531..3.947 is wide.
- Plan: (A) free-form optimal control for a lower-exposure exact pulse; certify with interval contraction
  (upper bound on the minimum). (B) lower-bound improvement only if (A) shows the true optimum is far above 3.531.

## R1 numerical optimal control
- opt.py: piecewise-constant u_j = a_j e^{i phi_j}, N equal steps, exact 2x2 step + closed-form step exposure
  (checked against expm + quad: agree to 1e-16). SLSQP with JAX gradients, constraints g-(z,-z^2,z^3)=0.
- First 4 random starts N=60: J = 4.00, 4.54, 4.63, 5.09 (residual <1e-9).
- 200-start random sweep N=60 (general phases, SLSQP, killed at 30 min after ~141 starts): best 3.9930. Rough landscape.
- locher.py: Locher Table 2 col. 4 (ansatz (6), T=12.72911958, Delta0/Omega0=-1.43281803, A1..4, alpha1..4)
  reproduced in my model with phase xi(t) - Delta0 (t - T/2): J = 3.947794 (N=4000), |r_k|^2 ~ 1e-7,
  g2/g1^2 = -1, g3/g1^3 = +1 to 4e-4. Confirms model, weights and the bit-flipped convention.
- warm.py: free-form (N=100, general phase) from Locher: 3.941880. With amplitude a_j in [0,1]: 3.919368
  (amplitude stays 1 except small dips at the ends and one interior step -> discretisation effect; phase
  develops two kinks near t~0.17T and 0.83T that the smooth sine ansatz cannot represent).
- Antisymmetric family (optsym.py, phi_{N-1-j} = -phi_j, |u|=1; then every sector propagator is a symmetric
  SU(2) matrix, r_k(T) purely imaginary, 5 real equations): from Locher, N=100: J = 3.918233884604, endpoint
  error 6e-15, T = 12.9561.
- Bug found and fixed: residual Im(g2 conj g1^2) also vanishes on the trivial identity branch (T->0);
  multistart collapsed there. Now residual uses angle(-Z2), angle(Z3).

## R3 (early) rigorous certificate
- cert.py (python-flint 0.9 Arb balls, 256 bits, independent of JAX code): exact rational phases q_j = int/1e12,
  5-parameter odd correction family p=(S,a,b,c,d), centred-form Krawczyk test with analytic Lipschitz bounds
  (plain interval propagation over the box wrapped to ||I-QJ||=1.01 -> replaced by centre evaluation + explicit
  second-derivative bounds from ||dU||,||d2U|| <= w).
- pulse_test.json (N=100 from Locher basin): ||QF(p0)|| < 2.2e-16, ||I-QJ(B)|| < 0.0048, rho = 1e-9 -> contraction;
  Re Z2 < -0.9999998, Re Z3 > 0.9999997 on box. EXACT GATE EXISTS, exposure in [3.9182323, 3.9182355].
  => certified upper bound on the minimum exposure 3.918236 < 3.9478 (Locher).

## R2 red team (independent implementation)
- redteam.py: full 3-atom Hilbert space {0,1,r}^3 minus doubly-excited states (20 states), global drive
  (1/2)(u|r><1| + h.c.) on each atom, scipy eigh per step, exposure = (1/8) sum over the 8 inputs of
  int P_Rydberg, composite Simpson inside each step. No sector reduction, no closed-form exposure.
  N=100 pulse: exposure 3.918233884604003 (sector code 3.918233884604496), gate error 1.9e-14, off-diag 1.8e-15.
  N=200 pulse: 3.916082435299058 vs 3.916082435299506; gate error 3.6e-14. Sector reduction confirmed.

## R1 continued
- JAX SLSQP costs ~12-47 ms/iteration here; general-phase N=300 and SLSQP N=200 runs hit the 30-min cap (killed).
- alopt.py (augmented Lagrangian + L-BFGS, SLSQP polish): N=200 from the N=100 symmetric optimum:
  J = 3.916082435299, T = 12.938489, endpoint error 1.2e-14.
- cert N=200 (pulse_N200.json): contraction ||QF|| < 6.9e-16, ||I-QJ|| < 0.0048, rho 1e-9; exposure in
  [3.9160809, 3.9160840]. Certified upper bound 3.916084.
- CZ calibration (czsym.py, same machinery, 2 atoms, Locher CZ T_R-optimal start, N=100 symmetric):
  2.936043 vs Zhao et al.'s exact floor 2.931288 (as quoted in issue 61). Numerics sit 0.16% above a proven floor
  for 2 atoms -> evidence that the 3-atom minimum is near 3.91 and the 3.531 SOS floor is ~10% loose.
- Symmetric multistart N=60 (sign-aware residual, 3000-iteration cap): after 22 starts best 3.96668 (T=19.45),
  3.96671 (T=18.60), 3.96981 (T=20.02): a second, long-duration basin. Other starts 4.18+.
- Symmetric multistart final tally (stopped at 98 starts, 47 converged): best 3.9276, 3.9305, 3.9354, 3.9432 at
  N=60, versus the Locher basin at N=60: 3.923452 (alopt from the N=100 optimum). No lower basin found.
- Alternative basin (seed 3411, T~16.6, 3.9432 at N=60) refined by exact repetition to N=240: 3.916662
  (T=16.08, endpoint 2e-10), close to the Locher basin at the same N (~3.9158). The two may share a continuum
  limit (fast phase alternation can emulate |u|<1, so the duration is not pinned). N=480 run started.
- First N-continuation via linear interpolation broke this basin (2pi phase wraps): 4.17. Fixed by exact repetition.
- alopt N=400: 3.915549048121 (T=12.934053); N=800 (AL, |R|=1.6e-12, no SLSQP polish; the polish stalled >25 min
  and was killed): 3.915415970189 (T=12.932925). Sequence 3.918234, 3.916082, 3.915549, 3.915416 for N=100..800:
  differences 2.15e-3, 5.3e-4, 1.33e-4 (ratio 4, O(1/N^2)); extrapolated continuum about 3.91537.

## R3 final certificates and clean replay
- prep.py rounds the half phase list to integers/1e12, Newton-corrects p=(S,a,b,c,d) at exact points
  (|F| 1e-22..1e-25), writes the rational preconditioner Q ~ J^-1 (cond J about 419).
- cert.py, rho = 1e-12: N=400 exposure <= 3.91554904968652; N=800 exposure <= 3.91541597175412
  (||QF(p0)|| < 5.8e-16, ||I-QJ(B)|| < 4.8e-6, Re Z2 < -0.9999999998, Re Z3 > 0.9999999998).
- redteam N=800: full-space exposure 3.9154159701888505 vs Arb centre 3.9154159701886026; gate error 1.2e-13.
- negative.py: one phase +1e-3, duration +1e-6, rho 1e-17, Q sign-flipped -> all NOT CERTIFIED.
- Clean replay: fresh venv (python 3.13.14, python-flint 0.9.0, numpy 2.5.5, scipy 1.18.1), fresh copy of the
  package, python -I: all four pulses valid; output saved as check_output.txt.
- Official checker not obtained (gated HF package); it scores lower-bound certificates, not applicable here.

## Verdict
- Upper-bound result survives R2 and R3: the minimum exposure is in [3.53118 (Titov, #288), 3.915416 (this work)].
- Lower bound not improved (Titov's 143-block SDP is beyond this budget). The CZ calibration and continuum value
  suggest the optimum is about 3.9154, so the remaining gap lies mainly in the SOS lower bound.
- Package: submissions/P73 (README.md, submission/pulse.json, verify/, search/, extra/, check_output.txt, issue_draft.md).
  Nothing was posted.
- Alternative basin AL at N=480 (T=15.958): J = 3.915679 (|R| 1e-8, run still polishing when packaged).
  N=240 -> 480 difference 9.8e-4; O(1/N^2) extrapolation about 3.91535, the same continuum value as the
  Locher basin (about 3.91537). Two distinct pulse families converge to about 3.9154 (evidence only, not proof).
