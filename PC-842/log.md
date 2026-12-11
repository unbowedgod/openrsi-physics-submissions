# PC-842 work log (kagome bond percolation bounds)

## 2026-12-11 R1 start
- Catalog entry PC-000842 read (dl/commons_founding.json). No platform checker; judged by review.
- Tracker: #89 (problem, proposer J. M. Napoles-Duarte), #221 (solution, Audited, grade A):
  0.523680100 <= p_c <= 0.525533999. BOTH sides from the same method: Wierman-Yu-Huang (2015) 6-terminal
  kagome/martini cell substitution, run as a *two-terminal* comparison (856 events = 203 exterior partitions x
  marked class pairs) at martini (s,t) points with exact critical curve
  F(s,t)=2s^3t^3-3s^3t^2-3s^2t^3+3s^2t^2+3s^2t-1. Upper witness p=0.525533999,(s,t)=(0.808,0.524278);
  lower witness p=0.523680100,(s,t)=(0.80796,0.524330). Repo napoles-uach/pc-842-kagome-percolation @cb9deff.
- Their binding events: upper: exterior {012}{345}, marked (0,3); lower: all singletons, marked (0,3).
  Both are NON-crossing partitions, so restricting to planar (non-crossing) exteriors gives nothing at 1 cell.

## P18 transfer decision (see p18_transfer.md)
- Formal transfer OK (S = L(kagome) 6-regular, S* = L(dice) 7-regular, p_c(S*) = 1 - p_c ~ 0.4756), but columns are
  mandatory (1 site/column -> p < q fails at first step), L must be a proper subgraph of S*, and the total loss budget
  is 7.2e-4 vs 0.031 achieved by the P18 family on Z^2. NOT BUILT.

## Substitution route (own re-implementation: cells.py, scan.py, scan2.py)
- 1-cell landscape reproduces #221 limits: upper fails just above 0.52553, lower fails just above 0.52368 (s~0.808).
- First 2-cell scans on a coarse s grid looked WORSE than 1 cell; cause: the max over s is a sharp peak near 0.8075
  (the 1-cell run on the same grid is equally bad). Fine grid fixed it.
- active.py (active set chosen by min over all columns) was misleading (kept events that only bind at far-off s);
  replaced by evcache.py: all 218,790 planar events cached as packed bits (258 MB), full check 8 s per 16 columns.
- opt_full.py, 2 cells, upper: p=0.525460 -2.93e-5; 0.525465 -1.68e-5; 0.525470 -4.25e-6; 0.525475 +7.61e-6
  (s*=0.8074625). Zero ~0.5254718.
- 2 cells, lower at 0.52368 (critical t): min -5.586e-6 at s=0.808, identical to 1 cell -> lower side does not move
  (all-singleton 1-cell events re-embed via a dead-end neighbour cell).

## Exact certification (cert_check.py, R1)
- Validation: reproduces #221's exact minima 1.29538148e-07 (upper) and 1.10482068305e-05 (lower), 856 events each.
- 2-cell witness p=21019/40000, s=64597/80000, t=524989/1000000, F=+1.4235e-7:
  non-crossing exteriors (16,796 partitions, 218,790 events): min margin +7.531337094862e-06 exact, valid.
  ALL exteriors (115,975 partitions, 1,146,931 events): same min +7.5313e-06 (binding at a non-crossing partition),
  valid -> planarity not needed.

## R2 (r2_geom_check.py): independent geometry + bitmask closure + generator enumeration of F
- Cells built from kagome coordinates (selected hexagon colour class; martini = DOWN triangles -> stars), terminal
  order by angle around the shared tip, block law by explicit enumeration on real vertex ids, connectivity by bitmask
  closure. Martini F re-derived as P(all 3 joined) - P(none) of the 6-bond generator (exact equality).
  Non-crossing: identical exact min margin (same fraction) 7.5313e-06, 218,790 events. (6 min)

## R3 clean replay (fresh scratch dir, python -I, no caches): check_exact.py certificate.json
- all 6 rows as expected, exit 0, 9m20s. main 2-cell (all 115,975 exteriors, 1,146,931 events) +7.5313e-6 valid;
  #221 controls reproduced exactly; negatives: 1 cell at main witness -9.18e-5, 2 cells at 0.52546 -2.93e-5.
- CORRECTION: the info row (2 cells at #221 lower witness) gives 6.94e-6, NOT the 1-cell 1.10e-5; a genuinely
  2-cell event binds there. The frontier claim still holds: opt_full 2 lower vs scan2 1 lower, optimised over s:
  p=0.52369: -8.8133e-6 both; p=0.5237: -2.9391e-5 both (binding: all-singleton 1-cell event re-embedded).
  2-cell 0.52367 +2.03e-5 / 0.52368 +7.39e-6 (1-cell +3.23e-5 / +1.17e-5). Docs fixed; R3 rerun with new row name.
- R2 all exteriors (115,975 partitions, 1,146,931 events): identical exact min fraction (7.5313e-06), valid.

## Package
- submissions/PC-842: README.md, log.md, check_output.txt, issue_draft.md, SHA256SUMS,
  submission/{PROOF.md, certificate.json, check_exact.py, check_geometry_r2.py}. Verdict: SUBMISSION READY (incremental:
  upper p_c < 0.525475 vs #221 0.525533999; lower unchanged). Nothing posted.

## P18 transfer analysis (full text, from work notes)

**Verdict: it transfers formally, but it cannot plausibly reach 0.52368, so I did not build it.**

## What P18 proves and needs

P18 (our p_c^site(Z^2) >= 0.5612) is a van den Berg–Ermakov comparison. Breadth-first exploration of S at density q
publishes bits that stochastically dominate Bernoulli(q) under every history. This is certified by invariant cones in
exact rationals. Every published 1 is a connection in a graph L, a subgraph of the matching graph S*, at density
p = 1-q. So if theta_S(q) > 0 then theta_L(1-q) > 0 and hence theta_{S*}(1-q) > 0. Russo's matching theorem,
p_c(S) + p_c(S*) = 1, then gives q <= p_c(S).

## Formal transfer: yes

Kagome bond percolation is site percolation on S = L(kagome), the line graph, which is 6-regular. Its matching partner
is S* = L(dice), the line graph of the dual (dice) lattice: two kagome bonds are S*-adjacent iff they lie on a common
kagome face. S* is 7-regular, and p_c^site(S*) = p_c^bond(dice) = 1 - p_c(kagome) ≈ 0.4756. Equivalently, one can
work with bond duality kagome <-> dice. The lattice-agnostic parts of P18 carry over verbatim: the factorization on the
discovery tree, the cone induction, the domination checks and the Strassen coupling. Only the geometry (L, columns,
kinds, missing-neighbour lemma) would need rebuilding.

## Practical transfer: no

1. **Columns are mandatory.** With one S*-site (or one dual bond) per S-site, a fresh connection has probability at
   most p = 1-q < q, so domination fails at the first expansion. Each S-site therefore needs a column of k >= 2
   S*-sites. That puts L on a coarse copy of S, so L is a proper subgraph of S*: adjacencies between columns of
   non-adjacent S-sites must be dropped. On Z^2 this structural loss was about 0.020 (p_c(L) ≈ 0.427, Monte Carlo
   in P18, vs p_c(S*) ≈ 0.4073). The domination loss was a further 0.012 (0.573 ceiling -> 0.5612 certified).
2. **The budget here is about 40 times smaller.** To beat 0.52368, the two losses together must stay below
   p_c - 0.52368 ≈ 7.2e-4. That would need p_c(L) <= 0.47632 while p_c(S*) ≈ 0.47560, i.e. L almost equal to S*
   and still column-structured, plus near-lossless domination. The best P18-family result anywhere sits 0.031 below
   the threshold (Z^2 site: 0.5612 vs 0.5927).
3. **There is no spare adjacency to feed the columns.** On Z^2 the method works because S* has twice the degree of S
   (8 vs 4), so each S-edge gets about 3 cross edges of L. Here S* has degree 7 against 6 for S. In the bond picture,
   kagome and dice both have exactly 2 edges per vertex. The near-balance p_c(S) ≈ 1/2 ≈ p_c(S*) is precisely what
   leaves no room for the method's intrinsic losses.

Conclusion: the P18 machinery would certify something far below the 2017 value 0.522551, so I did not build it.
P18 is a lower-bound method only, so it has nothing to offer the upper side.

## What is attackable (done in this work)

The tracker's method is the two-terminal substitution comparison of #221 (kagome vs (s,t)-martini, 6-terminal cells).

- **Upper side:** enlarging the substitution region to a 2-cell block (10 exposed terminals) gives a certified
  **p_c < 0.525475**, against #221's 0.525533999. See `submissions/PC-842`.
- **Lower side:** the 2-cell frontier equals the 1-cell frontier (optimised margins identical at p = 0.52369 and
  0.5237). The binding 1-cell events have all six tips as
  singletons. Each one reappears unchanged inside any block that contains a leaf cell (a cell attached to the rest of
  the block through a single shared tip): taking the rest of the block's exposed tips as singletons makes it a dead end.
  Block growth therefore cannot move the lower bound unless the block has no leaf cell (for example a triangle of 3
  cells, which is too large for this machine), and even then the gain is expected to be second order. Real progress on
  the lower side needs a richer reference family with a rigorous critical surface, not bigger blocks.

## 2026-12-11 Red-team referee and wording fixes
- Independent adversarial referee: verdict SOUND, no mathematical or computational gap. Report copied as
  `referee_report.md` (workspace paths removed). Exact recomputation with independent code reproduces the minimum
  margin +7.5313e-6 as the identical fraction; all 1,146,931 events positive (rigorously bounded float screen);
  Bell(10) = 115,975 partitions complete; F = +1.4235e-7 re-derived from the 6-bond generator, same exact fraction.
- Wording fixes applied (math unchanged): cite Bollobás–Riordan 2010 Corollary 2.3 with F = p_ABC − p_∅ (PROOF §1,
  §5; README; issue sources); credit #221's `rigorous/leaf_screen.py` for the leaf-cell argument (PROOF §6, issue
  Notes); state in the issue that the two-terminal criterion is weaker than the monotone coupling #89 asks for, and
  why it suffices; soften "block shape is exhausted" to a float-scan suggestion (README, issue Notes); add novelty
  sentence (README, issue Claim) and referee line (README). Optional referee issue 5 (tie with mirror event) not
  applied. SHA256SUMS regenerated. Nothing posted.
