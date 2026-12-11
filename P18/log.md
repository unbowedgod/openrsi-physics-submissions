# P18 work log — rigorous lower bound for p_c^site(Z^2)

## R0 literature/state (2026-12-10)
- Problem 18 (commons.json): goal = certified lower bound p_c >= x. Frozen benchmark record 0.5567 (Ashton, Oct 2026).
  HF package gated (401) -> no checker available locally; worked from public material.
- Post-freeze: Niedbala Giraudin hexagon 2611.00065v1: 0.556921 (scalar interval recursion + sibling order).
  Su Xu hexagon 2611.01212v1: 0.55855 (thinning of double majority successes + missing-neighbor lemma).
  Left-to-Solve PR lefttosolve2/open-math-agents#241732 (cj-55m, Codex): candidate 0.560235 (tilted thinning +
  minority retention), unreviewed; mentioned in issue #98 comments.
- Ashton: exact cone-BP of vdB-E without thinning saturates at 0.556788090.
- Downloaded: ashton/ (README, PROOF, window.py), lit/xu, lit/ng (sources), lit/lts (README, run.py).

## Plan
Generalize Ashton's invariant-cone BP to include publication kernels (thinning) + geometric slot constraints +
sibling order; evaluate the LtS kernel exactly (cones instead of scalar intervals); optimize kernel parameters;
certify invariant cones in exact rationals.

## R1 float prototype cone.py (invariant-cone BP + publication kernels)
- Bug found & fixed: prior counted twice (tensors already include pi(t)).
- natural kernel, no geometry, no order: threshold 0.5567880899  == Ashton's 0.556788090 (reproduced).
- natural + missing-neighbour lemma: 0.5568984; + sibling order refinement (BFS, bend/straight/minority): 0.5573874.
- LtS kernel (d=delta=0.0571262, w=0.602845, h=0.975093 from their formulas) at q=0.560235: exact-cone min margin
  +1.38e-7 (unrefined), +1.41e-7 (refined); worst event "at least one majority child", as LtS states.
  => independent confirmation of the LtS candidate (in my model of their kernel).
- Monte Carlo (pcL.py, 256^2, 200 samples/pt, top-bottom crossing): S* crossing 0.5 at p~0.408 (p_c(S*)=0.4073 ok);
  vdB-E graph L crosses 0.5 at p~0.427 => any L-based comparison is capped near 1-p_c(L) ~ 0.573 (heuristic).
- Exact cone for LtS kernel: cavity posteriors are 1-parameter (P11/P01 = p/q always); v-interval [0.4847,0.8705]
  for majority kind — v_min equals LtS's Z=0.48470422, so their scalar analysis is already tight for their kernel.
  Gains must come from parameter optimisation / richer kernels.
- check_exact.py (independent exact-rational checker, stdlib) + build_cert.py: certificate for LtS kernel at
  q=112047/200000: valid, min domination margin 1.4118e-7, cone slack 1.5e-12, cavity slack 4.3e-9
  (1008 cone images, 1392 cavity images, 100884 domination checks, 54 s). => LtS 0.560235 independently certified
  by a different (cone) argument, modulo the common framework lemmas.
- NM on LtS 4 params (d,delta,w,h): q=0.5615 margin -2.11e-3 (from -2.45e-3); q=0.5625 -4.08e-3. Family near-optimal.
- Heuristic cap: with no adverse evidence the cavity v fixed point v*=(-p+sqrt(p^2+4pq))/(2q) ~0.575; the binding
  event (>=1 of 2 majority) needs v >= (q/alpha*-1)/q, alpha*=(p^2-q^4)/(q^2-q^4) => scheme cap ~0.562 unless tilting
  raises v above v*.
- Worst chain identified: same-type majority vertices with record (b success, other majority failure); fixed point
  v = (qv+p)(D+dl p)/(q^2+(qv+p)(D-dl pq)) reproduces v_min=0.4847 at LtS params. Only shapes with two fresh
  majority slots are binding (others slack ~0.017).
- Extra levers tested: e10/e11 (thin non-10 child at single-majority strong sender): no effect on worst margin;
  dw (thin weak double success): hurts (-6e-5 at dw=0.005).
- NM 6 params at q=0.5606: best margin -3.63e-4 (d10=0.1027, d11=0.0422, asymmetric!). NM 10 params at 0.5610:
  -1.05e-3. Estimated threshold of the LtS-type family under exact analysis ~0.5604.
- Reduced chain model (chain.py; binding configuration only, arbitrary 21-param kernel): reproduces LtS 0.5602351
  exactly; natural kernel 0.5583. NM over 21 params reached 0.56259 (run killed by timeout before printing params).
- Full model, Kernel2 12 params (o3_*): q=0.5604 margin +2.00e-4 / +2.12e-4  => beats 0.560235 in float model.
- Certification issue: centroid-inflated cones fail exactly at a self-referential vertex (min-kind vertex whose
  minority child is min-kind); fixed by OUTER iteration (build_cert2.py): C_0 = simplex, C_{n+1}=hull(F(C_n) u ones)
  is nested hence invariant; cavity I_0=[0,10] likewise; 15 steps; vertices pushed out 1e-12, cavity widened 1e-10;
  check_exact now recomputes the exact convex hull of the certificate generators.
- **EXACT CERTIFICATE VALID at q=1401/2500=0.5604** (Kernel2 params p5604.json, cert_5604.json):
  min domination margin 2.1202e-4 (worst: 'at least one of two majority'), 6864 cone images, 5076 cavity images,
  100884 domination checks.
- R2 checker negative tests: q changed to 0.5612 in cert -> rejected (cone not invariant); cavity lo tampered ->
  rejected; e10=0.5 -> rejected; proper certificate rebuilt at q=0.5612 with same kernel -> rejected
  ('domination fails', -1.73e-3, event both-majority). Float and exact margins agree (2.12019e-4).
- Kernel family extended with pair-type thinning (oo/tt/to/ot per strong sender) following the chain-model optimum;
  chain params plugged directly into full model fail (-3.8e-3 at 0.5604, 'both majority' events) -> running full
  16-param NM (o4_a from LtS-type start at 0.5608, o4_b from chain start at 0.5612).
- NM 16 params (pair-type) at q=0.5608 from LtS-type start: margin +4.59e-4 (o4_a.txt). Next: 0.5615 (o5_a).
- **EXACT CERTIFICATE VALID at q=701/1250=0.5608** (p5608.json, cert_5608.json): margin 4.5929e-4, 12376 cone images, 7572 cavity images.
- o4_b (chain start, q=0.5612): margin -8.95e-4.
- bruteforce.py (real Z^2 process, brute-force posteriors, NMAX=10): 300 runs, 882 expansion checks, min dom margin 1.51e-3, min cavity gap 0.0445; all consistent with cert_5608.
- o5_a (q=0.5615): margin -6.87e-4. Interpolated threshold ~0.5611. Running o6_a (0.5610), o6_b (0.5611).
- bruteforce with biased state sampling (p_sample=0.3, 300 runs, 793 checks): min dom 1.85e-3, min cavity gap 0.0305; consistent.
- o6_a (0.5610): margin +4.63e-4; o6_b (0.5611): +1.78e-4. o6_a params re-evaluated: 0.5611 +2.69e-4, 0.5612 +7.56e-5,
  0.5613 -1.48e-4. Running o7_a (0.5613), o7_b (0.5614) from o6_a.
- **EXACT CERTIFICATE VALID at q=1403/2500=0.5612** (p5612.json, cert_5612.json): margin 7.5636e-5, 10080 cone images, 6592 cavity images.
- o7_a (0.5613): -1.11e-4; o7_b (0.5614): -3.07e-4 -> stop. FINAL CLAIM q = 1403/2500 = 0.5612.
- bruteforce on cert_5612: plain 300 runs/889 checks min dom 1.14e-3 cav gap 0.0419; biased(0.3) 300 runs/809 checks min dom 1.14e-3 cav gap 0.0325. R3: fresh dir, rebuild from p5612.json byte-identical (sha256 a09a2950...), python -I check valid.

## R3 / packaging
- Final claim p_c >= 1403/2500 = 0.5612. Package assembled in submissions/P18 (README, PROOF, certificate, checker,
  tools, check_output with LtS re-certification, negative control, byte-identical rebuild, brute-force runs).
- Not done: official checker (gated, HTTP 401); human expert review; redacted trajectory export (to be added by the human).
