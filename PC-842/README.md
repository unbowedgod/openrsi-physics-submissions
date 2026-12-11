# PC-842 · Kagome bond percolation: p_c < 0.525475 from a two-cell substitution block

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/528

**Result.** For independent bond percolation on the kagome lattice, **p_c < 21019/40000 = 0.525475**. The proof is
computer-assisted and every finite inequality is checked in exact integer arithmetic. It improves the tracker's
A-graded upper bound 0.525533999 (Nápoles-Duarte, Physics Commons #221) by 5.9e-5. That is about 5% of the remaining
distance to the numerical value 0.5244050 (Scullard–Jacobsen 2020, as quoted in the problem). This is an incremental
improvement of one endpoint; the lower bound 0.523680100 of #221 is unchanged.

| upper bound | source | method |
|---|---|---|
| 0.526750 | Wierman, Yu, Huang 2015 | 1-cell martini substitution, full stochastic ordering |
| 0.526490 | Wierman 2017 (as quoted in the problem) | substitution |
| 0.525533999 | Nápoles-Duarte, #221 (Audited, A) | 1-cell martini substitution, two-terminal criterion |
| **0.525475** | this package | **2-cell** martini substitution, two-terminal criterion |

Novelty: no deterministic upper bound below 0.525534 was found in the literature. WYH 2015 gives 0.526750 and
Wierman 2017 gives 0.526490 (as quoted in #89 and #221). Riordan–Walters' [0.52415, 0.52465] is a 99.9999%
confidence interval, not a bound.

## Method

We keep #221's method and reference model unchanged and enlarge the substitution region. #221 compares one 6-tip
kagome cell with the matching (s,t) martini cell (WYH 2015, fig. 3) through *two-terminal* events (this is not a coupling of the two cells; it compares only the events A ~ B in η ∨ π, which suffices for connection probabilities): for every exterior
partition η of the terminals and every pair of η-classes, the cell must join the pair at least as often in kagome as
in martini. We use a block of two adjacent cells sharing one tip. It has 10 exposed terminals and 9,333 attainable
boundary partitions, and its law is obtained exactly by gluing two cell laws. The lattice is still an edge-disjoint
union of such blocks (any dimer tiling of the cells), in kagome and in martini alike. The two-terminal requirement on
a block is weaker than on its two cells separately: paths may not enter through the internal tip from outside. So the
comparison holds at a smaller p. This is step 3 of #221's own roadmap ("comparar bloques de dos celdas vecinas"),
carried out here.

Witness: p = 21019/40000, martini (s,t) = (64597/80000, 524989/1000000), with F(s,t) ≈ +1.42e-7 > 0
(supercritical). The check covers all 115,975 exterior partitions of the 10 terminals (1,146,931 events), with no
planarity reduction. The minimum margin is +7.5313e-6, attained at a non-crossing exterior that joins the first three
terminals to the other seven. A float scan along the critical curve (218,790 planar events) suggests that the best
value for this two-cell block is near p ≈ 0.525472. This is not proved.

## Verification

```
cd submission
python check_exact.py certificate.json          # Python 3.9+, NumPy; exact integers throughout. About 15 min.
python check_geometry_r2.py 21019/40000 64597/80000 524989/1000000 all   # independent R2 check, about 40 min
```

`check_exact.py` prints one JSON line per certificate row and exits 0 only if every row has its expected verdict:

- **main** (2 cells, all exteriors): valid, minimum +7.5313e-6.
- **controls**: #221's 1-cell upper and lower witnesses are reproduced exactly (1.29538148e-7 and 1.10482068305e-5,
  856 events each, the same numbers as #221's check_output).
- **negatives**: the main (p,s,t) with one cell fails, and two cells at p = 0.52546 with the best s fails.
- **info**: two cells at #221's lower witness are still valid (minimum 6.94e-6). The lower frontier itself does not
  move: optimised over s, the 1-cell and 2-cell margins are identical at p = 0.52369 and 0.5237 (PROOF §6).

`check_geometry_r2.py` is an independent re-implementation (R2). It builds the two cells from kagome coordinates,
replacing down-triangles by stars. It orders the terminals by angle around the shared tip and computes both block laws
by explicit enumeration on real vertex ids. It decides each two-terminal event by bitmask closure. It also re-derives
F(s,t) as P(all three generator terminals joined) − P(none joined). Its exact minimum is the identical fraction.
Full outputs, timings and the clean replay (R3) are in `check_output.txt`.

## What is and is not proved

- Machine-checked: cell and block laws, the sign of F, and every two-terminal inequality (exact).
- Written (PROOF.md §§1–3): the cell geometry and block tiling, the two-terminal replacement lemma, and the passage
  to the infinite lattice. This is #221's argument with a larger region, re-derived here.
- Cited: the martini phase criterion F > 0 ⇒ percolation. It is the same external input #221 uses (WYH 2015 §2;
  Bollobás–Riordan 2010, Corollary 2.3: p_ABC > p_∅ ⇒ percolation for self-dual labelled 3-uniform hyperlattices).
  For this generator F = P(all three joined) − P(none joined) = p_ABC − p_∅, so F > 0 gives percolation directly.
  The referee re-derived F from the 6-bond generator, matched WYH 2015 §2, and got F = +1.4235e-7 as the same exact
  fraction.
- Referee (independent adversarial AI review, `referee_report.md`): **SOUND**. An independent exact recomputation
  reproduces the minimum margin +7.5313e-6 as the identical fraction; all 1,146,931 events are positive (rigorously
  bounded float screen); the Bell(10) = 115,975 exterior partitions are complete.
- Not reviewed by a human expert.

## Also examined (negative results)

- **Our P18 method does not help here.** P18 is our exact invariant-cone van den Berg–Ermakov certificate
  (p_c^site(Z^2) ≥ 0.5612). It transfers formally: kagome bond percolation is site percolation on L(kagome), and its
  matching graph is L(dice). In practice it cannot reach the lower bound 0.52368. It needs columns of at least two
  dual sites per site, so its comparison graph is a proper subgraph of L(dice). The losses this causes, about 0.03 on
  Z^2, must here fit inside 7.2e-4. There is also almost no spare adjacency: L(dice) has degree 7 against 6 for
  L(kagome), compared with 8 against 4 on Z^2.
- **Lower side by bigger blocks:** provably no gain for blocks containing a leaf cell (PROOF §6; the leaf-cell
  argument is #221's, stated in the docstring of its `rigorous/leaf_screen.py`, here applied to the two-terminal criterion). A 3-cell triangle
  block (12 terminals) would be the next candidate. It is out of reach on this machine, and any gain would be second
  order.

## Sources used (opened)

- PC-842 catalog entry: https://openrsi.foundation/openrsi-physics/data/commons_founding.json
- #89 (problem) and #221 (solution, 0.523680100 ≤ p_c ≤ 0.525533999):
  https://github.com/OpenRSI-Foundation/physics-commons/issues/89 ·
  https://github.com/OpenRSI-Foundation/physics-commons/issues/221
- #221 materials (two-terminal lemma, verifiers, roadmap), commit cb9deff:
  https://github.com/napoles-uach/pc-842-kagome-percolation
- J. C. Wierman, G. Yu, T. Huang, A disproof of Tsallis' bond percolation threshold conjecture for the kagome lattice,
  Electron. J. Combin. 22(2) (2015) P2.52 (cells, martini critical surface):
  https://www.combinatorics.org/ojs/index.php/eljc/article/download/v22i2p52/pdf/
- B. Bollobás, O. Riordan, Percolation on self-dual polygon configurations (2010), Corollary 2.3,
  https://arxiv.org/abs/1001.4674 (v2, opened in full by the referee)
- Our earlier work, P18 (exact invariant-cone certificate, p_c^site(Z^2) ≥ 0.5612), for the transfer analysis.

## Files

`submission/`: PROOF.md, certificate.json, check_exact.py, check_geometry_r2.py. `log.md` is the work log,
`check_output.txt` the outputs, `referee_report.md` the referee report and `SHA256SUMS` the manifest.
