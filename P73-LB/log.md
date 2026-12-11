# P73-LB work log (Problem 73: lower bound on exposure of bit-flipped CCZ)

Times ET. Agent: Claude Code (Claude Opus 5.5).

## 2026-12-10 setup
- Read join.txt steps 2-5. commons.json entry no=73 (status partial; goal 7/2; D21 ~3.503).
- Issue #288 (Titov, accepted, AI-checked): stationary SOS storage certificate, bound 31060611855295/8796093022208 = 3.531182739527.
  Materials cloned at commit 5bd8ae1 into ext/titov (not redistributed).
- Issue #61 (Pinho): analytic 2.948465801415 via Zhao et al. companion state.
- HF task/check.py and task.md: HTTP 401 (gated, no HF token on this machine). Only README.md (card) is public.
  => the official checker cannot be run here; verification must use an independent exact verifier.
- Titov degree history (his log): deg3 2.940, deg4 3.283, deg5 3.3755, deg6 3.4697, sparse deg7 3.496, selected 7/8 -> 3.53118.
- Replayed Titov's audit.py on his certificate: OK (bound 31060611855295/8796093022208, 143 blocks, 20 s).
- Wrote verify/verify.py: independent exact verifier (stdlib; eliminates g gbar -> 1 - X Xbar, i.e. the opposite
  elimination to Titov's audit; own sqrt enclosures; checks reality, z-charge, identity, PD via Q - LL^T dominance, jump).
  On Titov's certificate: VERDICT 3.531182739527 (identity OK, min margin 4.93e-8). 34 s.
- Wrote search/lean.py: memory-lean IPM (same SDP as Titov's rebuild.py; Schur into one n x n array, KKT by
  Cholesky of H + A'^T A' plus f x f Schur, sparse A, dense-Cholesky linear fit). ~1.0 GB RSS at n=8749 vs ~3 GB.
  Iterates reproduce Titov's transcript digits (it1: 0.6397309767 / -0.0131286535). ~55 s/iteration single thread.
- grow2.py: Gram bases can be enlarged WITHOUT new moments (all reduced products already in moment set):
  makeB(2) 7672 -> 16776 basis monomials, moments stay 8660, Gram entries 632k -> 1.28M.
- Two-atom sanity (same stationary pipeline, sectors 1,2, cost (2|X1|^2+|X2|^2)/4): numeric SDP objectives
  deg4 2.78292, deg5 2.83831, deg6 2.86105, deg7 2.88052 -- all below Zhao's proven 2.931287735220 (consistent with
  Zhao Table 1: unsplit order 6 2.8625, order 8 2.8825*).
- Read Zhao et al. arXiv:2611.07388v2 (HTML, sources/zhao_v2.txt). Sec III.3: cumulative-exposure partition
  (cells in normalized cumulative exposure, interface + terminal SOS) lifts order-6 from 2.8625 (unsplit) to 2.9300.
  Titov's #288 certificate is single-cell stationary. Ceiling U only needs U > claimed bound (trajectories with
  exposure >= U satisfy the bound trivially), so no upper-bound pulse is needed.
- Plan: piecewise-linear-in-exposure storage V(h,x) = G_{j-1}(x) + (h-e_{j-1})/W_j (G_j - G_{j-1}) on knots e_j.
  Drift affine in xi -> two SOS conditions per cell (xi=0,1), continuity at nodes, terminal G_j(e)+n>=0 scalars.
- split.py + blocklean.py: piecewise-linear-in-exposure certificate, G_i = F + K_i (F common, any degree; K_i low
  degree so that c*K_i stays in the Gram moment span), block-diagonal IPM (one Schur block per cell-end measure).
  Two-atom deg 4 (U=2.95): stationary 2.78282; 5 Zhao cells 2.8001; 12 Chebyshev cells 2.8327; 24 cells 2.8597.
  (all < 2.931288 proven floor -> sanity OK; numerical objectives only.)
  Three-atom deg 4 stationary (my uniform words): 3.2830 (Titov deg4: 3.283169) -> reproduces.
- Killed grown-basis stationary run at it 10 (RSS 1.95 GB > 1 GB budget); dual 3.305 at it10, not informative yet.
- 3-atom deg4 12 Chebyshev cells U=3.95: dual 3.36327 (vs stationary 3.2830)
- Two-atom deg4: 48 Chebyshev cells 2.8765 (24: 2.8597, 12: 2.8327); U=2.90 with 12 cells 2.8362. Piecewise-linear
  cells converge slowly; Zhao's 5-cell order-6 2.9300 uses V polynomial in cell coordinate xi with joint (xi,x) SOS.
  -> implementing split2.py (xi-polynomial cells, xi(1-xi) localizing, continuity at interfaces, univariate terminal SOS).
- 3-atom deg4 24 linear cells: dual ~3.36-3.39 at it 28 (killed; superseded by xi-polynomial cells).
- split2 (xi-poly, continuity by substitution): two-atom deg4 Zhao 5 cells U=2.95: 2.8703 (vs 2.8001 linear 5 cells).
- split2 three-atom deg4 Zhao 5 cells U=3.95: dual ~3.4363 (stationary 3.2830).
- split2 two-atom deg6 Zhao 5 cells: ~2.922-2.929 at it 27-29 (Zhao Table 1: 2.9300; floor 2.931288) -> sanity OK.
- split2 3-atom deg4 Zhao 5 cells U=3.6: dual 3.47536 (it39, err 5e-4); U matters (U=3.95: 3.436). cheb10 U=3.95 run killed.
- split2 3-atom deg4 Zhao cells: U=3.55 -> 3.4863; U=3.50 -> 3.5001 (~U). Degree-4 saturates near 3.50.
- Exact pipeline works: recover2.py + verify/verify_xi.py; deg3 Zhao U=17/5 test certificate 3.063281662626 verified (identities exact, PD margin 1.4e-7). IPM fix: exact saddle solve for Gram-free columns + keep best iterate (err ~5e-6) + EPS reserve 1e-6.
- 3-atom deg4, 8 cells g:0,1/72,1/12,1/4,1/2,3/4,11/12,71/72,1, U=3.55: primal 3.600 / dual 3.595 (> U) -> U=3.55 certifiable in principle.
- verify/trajcheck.py (float, physical r-coordinates): on deg3 test cert, V(h,x)-h non-increasing (max step change -6e-8), Im V ~1e-16, -n-V1(0,x0)=3.06328 matches.
- RESULT 1: deg4, 8 cells (U=18/5, knots 0,1/20,3/10,9/10,9/5,27/10,33/10,71/20,18/5), EPS 1e-6, best iterate 39
  (err 7.9e-5). recover2 -> exact cert certs/g8_U3.6_cert.json (19.2 MB, sha256 6b526f4e...).
  verify_xi.py: identities exact, min PD margin 2.96e-7, VERDICT 15298199328257767079/4294967296000000000
  = 3.561889596343 > 3.531182739527 (Titov #288).
- R2 negative controls (verify/negative_xi.py) on certs/g8_U3.6_cert.json: bound+1, n-1, Gram entry +1/den,
  deleted localized block, broken reality, knot moved 0.1% -> all 6 REJECTED.
- blocklean: added iterative refinement (H-multiply validated vs kernel, rel err 5e-16); best = highest dual among
  accurate iterates. Launched deg4 8 cells U=3.58 and deg4 12 cells U=3.6.
- trajcheck on certs/g8_U3.6_cert.json: max step increase -2.7e-8, |Im V| 1e-14, -n - V1(0,x0) = 3.56189 OK.
- RESULT 2: deg4 8 cells U=3.58 (it cap 40, best it39 err 6.2e-5): exact cert certs/g8_U3.58_cert.json sha256 5b0223f5..., VERDICT 11497800192624477653/3221225472000000000 = 3.569386959270 (margin 4.6e-7).
- g12 U=3.6 40 it: dual 3.5704 (primal 3.617), unconverged. Relaunched g12 U=3.6 and g8 U=3.58 with 90 iterations.
- 14:20 ET: recover2 terminal fix. The terminal polynomials tau_j(xi) are quartics, strictly positive on [0,1] (min ~0.0047), but the IPM's terminal Gram basis ran to xi^7, so the unused high part was near-singular and the exact fit went indefinite (-3e-5). Fix: terminal Grams are re-solved from scratch at the minimal basis (s0: 1,xi,xi^2; s1: 1,xi), maximizing the smallest eigenvalue (Nelder-Mead on the 4-dim affine family), then the same exact pivot fit. Also: when -n-V_1(0,x0) > U, n is raised so the bound is exactly U (the slack goes to the terminal constants).
- RESULT 3: g12 U=18/5 (knots U*{0,1/144,1/36,1/12,1/6,1/3,1/2,2/3,5/6,11/12,35/36,143/144,1}), deg4, EPS 1e-6, 90 it, best iterate 49 (dual 3.6049 > U). verify_xi: identities exact, min PD margin 2.33e-7, certified 18/5 = 3.600000000000. sha256 bd00b09e... trajcheck: max step increase -8.4e-8, |Im V| 2.7e-14, -n - V_1(0,x0) = 1.74784 + 1.85216 = 3.60000.
- Launched g12 U=3.62 (90 it) to push further.
- R2 on certs/g12_U3.6_cert.json: negative_xi all 6 mutations rejected (bound+1, n-1, Gram +1/den, deleted localized block, reality broken, knot moved 0.1%); 2.5 min.
- Two-atom sanity at the same setting (run2.py 2 4 2.94 g12 7 9 90 7, EPS 1e-6): IPM converges to primal 2.910921 / dual 2.910888 (best kept iterate 49: dual 2.910756), below the proven floor 2.931287735220 (Zhao v2) although the ceiling U=2.94 is above it -> the ceiling/cell relaxation does not overshoot. Numeric only (recover2 is written for three sectors). Late mu~1e-12 Cholesky breakdown -> run2.py now falls back to the best iterate on LinAlgError.
- g12 U=3.62 (90 it): converged primal 3.60294 / dual 3.60317 (best kept iterate 52: 3.60034); peak RSS 1.37 GB (over the 1 GB budget). Degree 4 with 12 cells saturates near 3.603-3.61, so 18/5 is the result of this run; pushing further needs higher degree or more cells and more memory.
- R3 (14:35 ET): clean replay in a fresh directory with only verify_xi.py + unpacked certificate: identical sha256 bd00b09e..., VERDICT 18/5, 36 s.
- Package assembled in claude-submissions/P73-LB. Nothing posted.
