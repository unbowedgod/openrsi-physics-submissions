# P100 work log (qutrit Strange-state distillation threshold)

## Setup (2026-12-10)
- Problem 100 (`frontier-qutrit-strange-distill`). HF package gated (task.md/check.py return 401; only README public). Record: Golay 0.387154346471795 (L2). Target 2/5.
- Prior issue #238 (Titov, accepted B): Golay 88 one-site syndrome recovery (yield), proof that other Golay syndromes/origins and all two-site Clifford modifications of Golay do not beat 0.38715. Materials fetched to `titov/` (public GitHub). Submission format seen there: `{"n", "stabilizers": [2n-char strings x|z], "origin": 2n-char}`.
- Literature (opened): Prakash 2003.02717; Prakash & Singhal 2408.00436 (exhaustive: all [[n,1]]_3, n<=9, TRIVIAL syndrome only; all transversal-Clifford CSS n<=23 odd; [[11,1]] from [[12,0,6]]); Zurel-Jana-de Silva 2603.18560v2 (QR codes over F9: 11:0.38715, 17:0.34394, 23:0.16636, 41:0.31877, 47:0.04864); Wang 2611.17823.

## Formalism (own implementation, qdist.py)
- C = stabilizer space (isotropic, dim n-1), C^perp (dim n+1), origin a. t=(e-1)/2.
  D = sum_{v in C} w^{[a,v]} t^{wt v}, F = same over C^perp, f(e) = 3/4 + F/(4D). f<e  <=>  F < (1+8t) D.
- Wigner view: per-site quasi-probabilities (4e-3)/9 at origin, (3-e)/18 elsewhere; protocol = coset sums.
- Reproduced Golay zero origin threshold 0.38715434647179553 and X1-origin 0.2042143970205837 (matches checker values quoted in #238).
- search.py: all 3^(n+1) origins at once via FFT over C^perp coordinates (verified against direct polys(), test_axes.py).
- Graph form of every [[n,1]] code up to LC: C = {(x, xG) : x.gamma = 0}, G symmetric zero-diag, gamma != 0 (reference vertex of an (n+1)-qutrit graph state).

## R1 runs
- n=3: 81 codes, all origins: no code distils (threshold 0).
- n=4: 2916 codes: only grid-artifact thresholds <= 0.0016 (no distillation).
- n=5 exhaustive (graph form, all origins) was started but accidentally killed by my own process-kill pattern before finishing; superseded by cyclic + later runs (rerun pending if time).
- Annealing over random graph codes (anneal.py threshold objective, anneal2/anneal3 smooth J = max f(e)/e on [0.02,0.40], with origin as variable): n=6,7,9,11,13 stalled at J≈1.8-2.6 (Golay J=1.069). Landscape too rough; abandoned.
- Golay neighbourhood (C' = hyperplane of C + new isotropic vector; nbr.py): 300 random neighbours, best non-identical J=1.37 (thr≈0.306), median 1.94. Greedy walk never left Golay in ~6000 steps. Golay is an isolated peak.
- Delsarte-type LP (lp.py/lp2.py/lp3.py): f(e)<e is linear in the weight distribution A for zero origin. LP relaxation (MacWilliams B>=A>=0, plus 4 self-dual Lagrangian line distributions) is FAR too weak: at n=5 it admits a fake distribution with f(0.4)=0.34 while no real n=5 code distils; and numerics break for n>=11. Dead end without much stronger constraints.
- Useful decomposition (zero origin, odd n): f<e <=> H(e)=sum_{v in C}(-1)^{w}g_w(e)<0, g_w=|p||t|^w - 3^{-(n-1)}|p|^{n-w}q^w, p=4e-3,q=(3-e)/2,t=(e-1)/2. At e=0.4,n=11: odd low weights (3,5) and even high weights (8,10) help; Golay H(0.4)=+0.18.

## Additive cyclic codes (cyclic.py, cyc_eval.py)
- All F3-linear cyclic [[n,1]] codes, gcd(n,3)=1: decomposition over irreducible factors of X^n-1 (pairs: any submodule + annihilator; self-reciprocal: Lagrangian lines; degree-1: one zero component). Counts: n=4:32, 5:10, 7:28, 8:384, 10:800, 11:246, 13:900, 14:6272, 16:32256.
- Results (zero origin, grid 3000 pts): n=4,5,7,8,10: no code distils (also all origins for n<=8, per distinct zero-origin class). n=11: only the two Golay codes distil (0.38702 grid = 0.387154), 244 others do not.
- Memory crashes (shared laptop at ~0.6-0.9 GB free RAM) killed first n=13/14 runs; rewrote: lean.py (constant-memory weight distribution), cyc_eval2.py (resumable), orbit_scan.py (orbit reduction under coordinate multipliers i->ui, u in Z_n^*, and global SL(2,3); valid also for best-over-origins since the group acts on (code, origin) pairs).
- check_cyclic.py (R2): random cyclic spans that are isotropic of dim n-1 always land in the enumeration (n=5: all 10 hit; n=7: 24/28 hit); enumeration has no duplicates. Orbit sums reproduce total code counts.
- Negacyclic (X^n=-1): odd n equivalent to cyclic (site signs), even n has no [[n,1]] negacyclic codes (no degree-1 factor). Nothing new.

### Cyclic results
- Zero origin: n=13: 276 of 900 codes (4 of 22 orbits) distil, LINEAR suppression: best f ~ (13/49)e, threshold 0.29383270506832 (root of 7137e^10-51264e^9+167952e^8-325584e^7+403406e^6-314544e^5+127692e^4+9936e^3-40743e^2+19440e-2916), acceptance at e=0: 49/746496. Other orbits 0.2805, 0.2546, 0.2476. Code: best_n13_protocol.json (label f1:L(0:1)|f3:L(1:0)|d1:0). Cross-checked by direct C^perp sum (r2_n13.py): 0.2938327050683261. (Zurel et al.: the 13-qutrit QR code does not distil; these are non-QR additive cyclic codes.)
- n=14 zero origin: none distil (expected for even n: zero-origin output lies in the parity +1 sector).
- All origins (all syndromes x all logical Wigner origins), orbit representatives: n=4,5,7,8,10: nothing distils; n=11: only Golay; Golay's best origin is the standard one.
- EXACT CERTIFICATE (cert.py; integer coefficients, Fraction arithmetic): for every orbit rep and every distinct (D,F) origin class, a rational witness e_w <= 0.387 with f(e_w) >= e_w or zero acceptance. n=4: 48 classes, 5: 21, 7: 191, 8: 5004, 10: 74212, 11: 46915 + 1 exempt (Golay standard branch, checked f<e at 0.3871, f>=e at 0.3872). n=13 zero origin: 22 orbits certified.
- n=13 all-origins: float screen (lean_allorig.py, grid 0.01..0.42) running; n=14, n=16 all-origins too heavy for this machine -> NEEDS_BIG_BOX.md.
- n=13 all origins (float screen, grid 0.01..0.42 step 0.01, orbit reps, 22 orbits = 900 codes): highest grid point reached by any (code, origin) is 0.29; no code/origin reaches 0.30. Stopped the n=14 all-origin screen (too slow/memory-heavy here; see NEEDS_BIG_BOX.md).

## Verdict
- No protocol beating Golay (0.387154) found. Target 2/5 not reached.
- Partial/negative result: exact certificate that no additive cyclic [[n,1]]_3 code with n in {4,5,7,8,10,11}, under ANY syndrome and ANY logical Wigner origin, beats Golay; Golay is the unique cyclic distiller for n<=11. n=13: zero origin certified exactly; all origins float-screened (<0.30). New n=13 cyclic distillers with linear suppression, best threshold 0.29383270506832.
- Package: submissions/P100 (PARTIAL).
