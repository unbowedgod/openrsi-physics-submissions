# P63 log: positive edge covariance in the arboreal gas (Claude Code run)

Times are ET. Rules: local work only; nothing public is posted.

## 2026-12-10: setup and state of the art

* Read join.txt (steps 2-5), catalog entry 63 (`commons.json`), issues #150 (Soga, wheels; plus the
  gawakkyu0603-bit comment on rank-one K(4,n)) and #377 (Titov, column-weighted K(m,n), m <= 6). Both
  accepted as "Checker-accepted" partial results with L0/score 0. Saved: `issue150.json`, `issue377.json`.
* Earlier local work by another session (not public) (R1+R2; column certificates for
  K(k,n), widths up to 12, all positive; sweeps over all biconnected graphs on at most 8 vertices with
  random power-of-2 weights: all negative; optimizer searches: all negative). Their column result
  overlaps #377 (posted 2026-12-09 by Titov), so it is not new. Their open items: arbitrary-weight
  K(4,4) disjoint pairs and the 8-vertex weighted case (Erickson's sign ansatz fails there).
* Organizer README (public part, public dataset card; task/check.py is gated, HTTP 401
  re-checked today): side results of the official runs give exact certificates for all positive
  activities on K7, on cycle rank <= 6 and on <= 15 edges. Erickson's thesis (Thm 5.3.1 / Cor 5.3.2,
  read in an earlier local download of the thesis): every graph on <= 7 vertices is I-Rayleigh, via a
  signed sum-of-squares form; the form was not found for most 8-vertex graphs.
* So the smallest open class for weighted graphs is 8 vertices with >= 16 edges and cycle rank >= 7
  (e.g. K(4,4), the cube, V8, K8).

Plan: (1) build an independent exact Rayleigh-difference generator; (2) try a budgeted AM-GM
("midpoint") certificate, an LP whose exact rational solution proves Delta >= 0 for ALL positive
weights on a given graph and pair; (3) aim at K(4,4) arbitrary weights and then K8 (which by
deletion limits covers every simple graph on 8 vertices); (4) any pair whose certificate fails is a
place to search for a counterexample.

## 2026-12-10: certificate attempts on K(4,4) disjoint pair (arbitrary weights)

* `delta.cpp` (new, independent): Delta = B*C - A*D over the 14 unmarked variables (cov numerator =
  -y_e y_f Delta). K4 opposite: one -2 coefficient; K(4,4) incident: 495,757 terms, all positive;
  K(4,4) disjoint: 221,612 terms, 33,667 negative (matches the earlier local run).
* Midpoint (AM-GM pair) LP (`cand.cpp`, `lp_cert.py`): K4 certified exactly; K(4,4) disjoint is
  INFEASIBLE even with all 399,171 candidate pairs. The Farkas dual (`farkas.py`) is supported on 122
  coefficients -2 plus one coefficient 1 at x^{2s}, where s+e+f is a Hamiltonian cycle: the top
  degree part of Delta is the spanning-tree Rayleigh difference = P^2 (P = signed spanning 2-forest
  sum, Kirchhoff/Burton-Pemantle); verified exactly (`layers.py`). Perfect squares with many cross
  terms are invisible to diagonally dominant certificates.
* After subtracting P^2, the next obstruction is at degree 11 (x_g times squares). The natural guess
  sum_g x_g P_{G/g}^2 overshoots (min coefficient -136): wrong. A real SOS/SDP is needed; R1 of the
  earlier run also stalled here. Parked.

## 2026-12-10: high-activity degenerate regime (new search direction)

* Read Ciceksiz-Ravichandran arXiv:2610.00549 (earlier local download of the PDF text):
  Delta(lambda x) = H0 lambda^{2n-4} + H1 lambda^{2n-5} + O(lambda^{2n-6}); H0 = tau^2 u_e(f)^2, and if
  H0 = 0, H1 is an electrical sum of squares (Thm 1.5); both vanish iff an equipotential
  decomposition holds (Cor 1.7). The doubly degenerate case is NOT settled there.
* Observation: if V = U + W with e inside U, f inside W, and the U-W cross edges carry rank-one
  weights alpha_u beta_w (any internal graphs/weights), then W is equipotential for the e-current and
  U for the f-current, so H0 = H1 = 0. A negative H2 there would give a counterexample at large
  lambda. Scanning this family exactly.
* `ray.cpp` (GMP, exact Delta(lambda) along lambda*x) + `azb.py`: the A-Z-B family (no A-B edges,
  rank-one A-Z and Z-B weights, |Z| = 3,4) gives top degree exactly 2n-6 in all 18 random instances
  (7-10 vertices, 15-33 edges), confirming H0 = H1 = 0, and H2 > 0 with all lower coefficients
  positive. Correction to the first note above: rank-one U-W weights alone do NOT kill H1 (K4 gives
  Delta(lambda) = 4 lambda^3 + 2 lambda^2); the separator Z is needed. No counterexample here.
  (Separator |Z| <= 2 is useless: Delta factorizes over 2-sums.) Schubr's three-terminal paper
  (26 Nov 2026) covers pairs of *added* edges across a 3-terminal interface, a different setting.

## 2026-12-10: RESULT R1, exact certificate for K(4,4) with arbitrary positive activities

* `erickson.py`: independent re-implementation of the Wagner/Erickson signed-square form (thesis 5.2-5.3.1).
  Residual Delta - form: K4 = 0, K(4,4) incident = 0 (exact identity), K(4,4) disjoint = 24 terms
  (12 x -4, 12 x +4), matching the earlier run's raw residual.
* `flip.py`: one greedy sign flip (block S = {edge 8 = (2,6)}, cycle mask 9) -> 8 negatives (-4).
  No midpoint (AM-GM) repair exists for those 8 (no candidates).
* `sdp_repair.py`: freed the 22 Gram blocks touching the 8 negatives (sizes 6..58, 12,502 unknowns,
  8,018 monomial constraints), Clarabel, objective min trace. Solution blocks are numerically rank one.
  `exact_round.py`: rounded entries to multiples of 1/4: every block exactly PSD (rational LDL^T)
  and in fact exactly rank one, G = w w^T with w in {0, +-1, +-1/2}; residual R has 0 negative and
  15,419 positive coefficients.
* Certificate `out/K44_dis.cert.json` (710 blocks, 7,300 weighted terms, 16 non-integer weights):
      Delta = sum_S x^S (sum_u w_{S,u} x^u)^2 + R,   R >= 0 coefficientwise, R != 0.
  Hence Delta > 0 on the open orthant and Cov(1_e,1_f) = -y_e y_f Delta / Z^2 < 0 for ALL positive
  activities on K(4,4), for a disjoint pair. Incident pairs: Delta coefficientwise positive
  (495,757 terms), also covered in general by Schubr's incident theorem.
* `verify_cert.py` (stdlib only, shares no code with the generator): brute-force Delta over 2^14
  subsets (221,612 terms, 33,667 negative), expansion of the certificate with Fractions, residual
  0 negative / 15,419 positive, and 3 random rational points where the full 2^16-subset covariance
  numerator equals -y_e y_f Delta(x) < 0. VERIFIED (57 s, 340 MB).
* Scope probe: K(4,5) disjoint (k = 18) has 6,754,842 Delta terms, 1,342,589 negative; the C++ product
  alone peaked at 1.6 GB, beyond this run's memory budget, so no K(4,5) attempt. All 3-connected
  8-vertex 16-edge graphs: 413 graphs (from McKay's graph8c list), too many for this pipeline today.

## 2026-12-10: R2 red team

* Incident pairs: certificates with empty block lists (Delta coefficientwise positive) verified for a pair
  sharing a left vertex and a pair sharing a right vertex, so no automorphism argument is needed for
  incident pairs. Disjoint pairs: Aut(K(4,4)) (S4 x S4 x swap) is transitive on unordered disjoint edge
  pairs, and the certificate holds for arbitrary activities on all 14 unmarked edges, so every disjoint
  pair is covered.
* The verifier's Delta is tied to the true covariance by full 2^16-subset enumeration at random rational
  points (cov numerator = -y_e y_f Delta(x)), so a shared definitional error in A, B, C, D would be caught.
* Minor closure, written proof in README: deletion = set x_g = 0; contraction = coefficient of x_g^2,
  which is Delta of G/g. Proper minors of K(4,4) have <= 15 edges anyway, so the genuinely new graph is
  K(4,4) itself.
* Literature re-check: Physics Commons issues for "63", "arboreal" and "forest" (only #150 and #377 are
  Problem 63, plus the gawakkyu0603-bit rank-one K(4,n) comment on #150). arXiv abstracts opened:
  Tang-Zhang 2611.11993 (quantitative ratio bounds, q in [0,1], not a sign), Huang 2311.00965 (specific
  graphs). Web searches for a weighted K(4,4) forest certificate found nothing. Erickson's thesis lists
  K(4,4)-size graphs other than the cube and V8 as unresolved by the signed-square ansatz. The organizer
  card's exclusions (K7, cycle rank <= 6, <= 15 edges) do not contain K(4,4) (16 edges, cycle rank 9).

## 2026-12-10: R3 clean replay

* Fresh copy of submission/ in a scratch directory; `python -I verify_cert.py` on all three
  certificates (5 random points each) with Python 3.14, plus the disjoint one with the system Python
  3.9: all VERIFIED. Output in check_output.txt. The official checker was not run (gated, HTTP 401).
  It would score a non-counterexample L0 anyway.

Verdict: SUBMISSION READY as a *partial result* (no counterexample; the frontier task stays open).
