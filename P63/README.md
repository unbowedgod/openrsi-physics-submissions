# Problem 63: arbitrary-weight negative edge correlation on K(4,4)

**Result (partial; no counterexample).** In the arboreal gas (weighted unrooted random forest) on the
complete bipartite graph K(4,4), with **arbitrary positive activities on all 16 edges**, every pair of
distinct edges has strictly negative covariance. The disjoint-pair case is proved by an exact certificate
of the form

    Delta = sum_S x^S ( sum_u w_{S,u} x^u )^2 + R,     w_{S,u} in {0, +-1, +-1/2},   R >= 0 coefficientwise, R != 0,

where Delta is the Rayleigh difference over the 14 unmarked activities. The incident-pair case has Delta
with all coefficients positive. The certificate is a modified Wagner–Erickson signed-square form. The
unmodified signed form fails on K(4,4) by 12 coefficients equal to -4, and 22 of its 710 blocks were
replaced by exact rank-one Gram blocks found with a small SDP.

Why this is new as far as we found: K(4,4) has 16 edges and cycle rank 9, so it lies outside the
weighted exclusions reported on the organizer's dataset card (K7, cycle rank <= 6, at most 15 edges) and
outside Erickson's at-most-seven-vertex theorem. Issue #377 handles K(m,n) with one activity per column,
m <= 6. The comment on #150 handles K(4,n) with rank-one activities. Here n = 4 only, but every activity
is independent: 16 free activities instead of column or rank-one structure. Erickson's thesis reports
that the signed-square form was not found for 8-vertex graphs other than the cube and V8.

## Statement and proof

Let G be a graph, e != f edges, x the activities of the other edges. With forests F of G - {e,f}, let
A = sum_F x^F, B = sum_{F+e forest} x^F, C = sum_{F+f forest} x^F, D = sum_{F+e+f forest} x^F. Then
Z = A + y_e B + y_f C + y_e y_f D, and

    Z * Z_{ef} - Z_e * Z_f = - y_e y_f (B C - A D) = - y_e y_f Delta(x).

So Cov(1_e, 1_f) < 0 for all positive activities iff Delta > 0 on the open orthant. Delta does not
depend on y_e or y_f.

* **Disjoint pair** e = (0,4), f = (1,5) of K(4,4) (left side 0-3, right side 4-7). The certificate
  `submission/certificates/K44_disjoint.cert.json` lists 710 blocks (S, w_S). Each term x^S (w_S . x^u)^2
  is >= 0 on the orthant. The residual R = Delta - sum has 0 negative and 15,419 positive coefficients,
  so Delta >= R > 0. Aut(K(4,4)) acts transitively on unordered disjoint pairs, and the activities are
  arbitrary, so this covers every disjoint pair.
* **Incident pairs** (sharing a left vertex, or sharing a right vertex): Delta has 495,757 terms, all
  positive. Both are verified explicitly; general incident-pair results also exist in the literature.
* **Minors (nonstrict).** Deleting g sets x_g = 0. Contracting g gives Delta_{G/g} = [x_g^2] Delta_G, since
  forests of G containing g correspond to forests of G/g. Both preserve Delta >= 0 on the positive orthant
  (by continuity, and by dividing by x_g^2 and letting x_g go to infinity). So every minor of K(4,4)
  keeping e and f as non-loop edges, multigraphs included, has nonpositive covariance at all positive
  activities. Proper minors have at most 15 edges, so the new graph is K(4,4) itself.

What is **not** shown: no positive covariance was found, and the frontier task (score 100 for a
counterexample) remains open. Nothing is claimed for other 16-edge graphs or for K(4,n) with n >= 5.

## How the certificate was found (generator, not needed for checking)

1. `delta.cpp` / `layers.py`: exact Delta for the marked pair (221,612 terms, 33,667 negative).
2. Pairwise AM-GM (midpoint) LP: infeasible. The Farkas dual sits on the top-degree part, which is
   the spanning-tree Rayleigh difference = P^2 (signed 2-forest sum), a perfect square.
3. `erickson.py`: Wagner/Erickson signed-square form (Erickson thesis Sec. 5.3.1 signs). Residual has
   12 coefficients of -4.
4. `flip.py`: one greedy sign flip leaves 8 coefficients of -4.
5. `sdp_repair.py`: frees the 22 Gram blocks touching them (12,502 unknowns), Clarabel via cvxpy.
6. `exact_round.py`: rounds to multiples of 1/4. All blocks are exactly PSD and exactly rank one, and
   the residual is >= 0. `export_cert.py` writes the JSON.

Side exploration (not part of the claim): the high-activity expansion of Ciceksiz–Ravichandran
(H0 = transfer-current square, H1 an electrical sum of squares when H0 = 0). Graphs with a >= 3-vertex
separator Z that is equipotential for both currents (rank-one A–Z and Z–B activities) have
H0 = H1 = 0. In 18 exact random instances (7-10 vertices) the next coefficient H2 and all lower ones were
positive, so this route gave no counterexample (`ray.cpp`, `azb.py`).

## Reproduction

Checking (Python 3, standard library only, about 1 minute and 350 MB for the disjoint pair):

    cd submission
    python3 -I verify_cert.py certificates/K44_disjoint.cert.json 5
    python3 -I verify_cert.py certificates/K44_incident_left.cert.json 5
    python3 -I verify_cert.py certificates/K44_incident_right.cert.json 5

The verifier recomputes Delta by brute force over all 2^14 subsets and expands the certificate exactly
with Fractions. At random rational activities it checks that the full 2^16-subset covariance numerator
equals -y_e y_f Delta(x) < 0. Output: `check_output.txt`.

Regenerating (optional; needs a C++17 compiler, numpy, scipy, cvxpy, clarabel):

    cd submission/generator && mkdir -p g out && cp graphs/* g/
    python3 flip.py K44_dis && python3 sdp_repair.py K44_dis && python3 exact_round.py K44_dis 4 && python3 export_cert.py K44_dis

The SDP step peaks at about 1.4 GB of memory.

## Sources used

- Problem 63 statement and prior state: https://openrsi.foundation/openrsi-physics/#task-frontier-arboreal-gas-correlation
- Organizer dataset card (weighted exclusions K7, cycle rank <= 6, <= 15 edges; the task files are gated): https://huggingface.co/datasets/OpenPhysics-Bench/frontier-arboreal-gas-correlation
- Physics Commons #150 (weighted wheels; comment on rank-one K(4,n)): https://github.com/OpenRSI-Foundation/physics-commons/issues/150
- Physics Commons #377 (column-weighted K(m,n), m <= 6): https://github.com/OpenRSI-Foundation/physics-commons/issues/377
- A. Erickson, PhD thesis (Waterloo), Thm 5.3.1, Cor 5.3.2, Sec. 5.3.1 signs: https://uwspace.uwaterloo.ca/items/fac5cdd5-a289-460d-969a-5f51d0c60793/full
- R. A. Ciceksiz, M. Ravichandran, arXiv:2610.00549 (Thm 1.4, Thm 1.5, Cor 1.7): https://arxiv.org/abs/2610.00549
- S. Schubr, three-terminal interface paper, ed. 10 (abstract): https://research.luminaryoddities.org/negative-edge-correlation-three-terminal-forest-interface/v/10/files/Three_Terminal_Forest_Correlation_ed10.pdf
- P. Tang, Z. Zhang, arXiv:2611.11993 (abstract) and X. Huang, arXiv:2311.00965 (abstract), checked for overlap.
