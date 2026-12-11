# Proof that p_c(kagome, bond) < 21019/40000 = 0.525475

**Theorem.** For independent bond percolation on the kagome lattice with common bond probability p, the critical
point satisfies p_c < 21019/40000 = 0.525475.

The argument is the two-terminal substitution comparison of Nápoles-Duarte (Physics Commons #221), applied with a
larger substitution region. #221 uses a 1-cell, 6-terminal region; here it is a block of **two** adjacent cells with
10 exposed terminals. The reference model is the same (s,t) martini lattice of Wierman, Yu and Huang (2015). All
finite inequalities are checked exactly by `check_exact.py`; an independent second implementation is
`check_geometry_r2.py`.

## 1. Cells, blocks and the two lattices

**Cell** (WYH 2015, fig. 3). Fix one of the three colour classes of kagome hexagons; its centres form a triangular
lattice. A cell is a selected hexagon together with the six kagome triangles that share an edge with it. Its six
*tips* (the outer vertices of those triangles) are numbered 0..5 cyclically, the hexagon vertices 6..11, and triangle
i is (tip i, ring i-1, ring i). Each kagome triangle touches exactly one selected hexagon, so the cells are
bond-disjoint and cover every bond. Two cells meet only at a tip. The cell translated in the direction of tip i shares
our tip i as its tip i+3. Around a hexagon the triangles alternate up/down, so even i are (say) up-triangles and odd
i are down-triangles, identically in every cell.

**Martini lattice.** Replace every down-triangle by a 3-star (a new centre joined to its three corners). The result is
the martini lattice. Its generator is a kept up-triangle (bonds with probability t) together with the three arms
(probability s) attached to its corners. The terminals are the star centres, each lying in three generators. With
these probabilities the lattice percolates when

    F(s,t) = 2s^3t^3 - 3s^3t^2 - 3s^2t^3 + 3s^2t^2 + 3s^2t - 1 > 0,

which is the Scullard–Ziff self-dual critical surface as stated in WYH 2015 §2. The rigorous statement used is
Bollobás and Riordan (2010), **Corollary 2.3**: a labelled 3-uniform plane hyperlattice that is isomorphic to its dual
percolates if p_ABC > p_∅, where p_ABC = P(all three terminals of a generator joined) and p_∅ = P(none joined, i.e. no
two joined). Here the hyperlattice is the self-dual triangular one (the star centres are its vertices and the
up-triangle generators its hyperedges), the generator is D3-symmetric so the labelling does not matter, and
F = p_ABC − p_∅. So F > 0 implies percolation directly. `check_geometry_r2.py` re-derives F as P(all three terminals
joined) − P(none joined) by enumerating the 6-bond generator. The independent referee (`referee_report.md` §1d) did
the same, matched the WYH 2015 §2 polynomial identically, and got F = +1.4235e-7 as the same exact fraction. This phase
statement is the only external input. It is the same input #221 uses (stated there as an explicit hypothesis of the
Lean theorem).

**Martini cell.** The martini cell is the kagome cell with its odd triangles replaced by stars: 9 triangle bonds with
probability t and 9 arms with probability s. It has the same tips. So martini is the same union of cells, each cell
replaced by its martini version.

**Two-cell block.** Pair the cells by a dimer tiling of the triangular lattice of selected hexagons, for example
cells (2i, j) and (2i+1, j) in lattice coordinates. A block consists of cell A and the cell B obtained by translating
A in the direction of A's tip 0, so A.tip0 = B.tip3. The shared tip is a cut vertex of the block. All four of its
kagome bonds lie inside the block (two in A, two in B), so it is not exposed. The 10 exposed terminals in cyclic
boundary order are A.tips 1,2,3,4,5 followed by B.tips 4,5,0,1,2. Blocks are bond-disjoint, cover the lattice, and
meet only at exposed terminals. This holds identically in kagome and in martini, since in both the shared tip lies in
an up-triangle of A and a down-triangle (star) of B. All dimer orientations are equivalent: directions i and i+3 give
the same dimers, and a rotation by 120° maps the cell to itself.

For a block in a given state, π denotes the partition of its 10 exposed terminals induced by its own open bonds. P^K_p
and P^M_{s,t} denote the laws of π in the two models. Each block law is obtained exactly by gluing two copies of the
129-partition cell law at the shared tip.

## 2. Two-terminal block lemma (#221, restated for blocks)

Let G be any finite graph that is a union of bond-disjoint pieces, each a kagome or martini block or arbitrary other
independent bonds, possibly with some vertices identified. Fix two vertices o, z of G outside the interior of a block
β. Condition on every bond not in β. The exterior configuration induces a partition η of β's exposed terminals (two
terminals are equivalent when joined by an open path avoiding β's bonds; identifications count as open). Then:

* if o ↔ z already, the conditional probability of {o ↔ z} is 1;
* if the exterior cluster of o or of z does not touch β, it is 0;
* otherwise those clusters touch β in two distinct η-classes A and B, and o ↔ z iff A ~ B in η ∨ π. A path from o to z
  alternates between exterior segments and segments inside β, so it is described by η and π exactly; the interior
  vertices of β are touched only by β's bonds.

So P(o ↔ z | exterior) is 1, 0 or R_β(η, A, B) := P(A ~ B in η ∨ π).

Suppose that for every partition η of the 10 exposed terminals and every pair of distinct η-classes,
R_K(η,A,B) ≥ R_M(η,A,B). Then replacing one martini block by a kagome block does not decrease P(o ↔ z), whatever the
other pieces are. Replacing blocks one at a time gives P_K(o ↔ z) ≥ P_M(o ↔ z) on G. The certificate checks **all**
115,975 set partitions η of the 10 terminals, not only planar ones, so no planarity or symmetry reduction is used.

This two-terminal substitution is not a coupling: it compares only the events {A ~ B in η ∨ π}, which is enough for the
connection probability P(o ↔ z) but does not give a monotone coupling of the two block laws.

## 3. Passage to the infinite lattice

Take the origin o to be an exposed terminal; it is a vertex of both lattices. Let Λ_n be an increasing sequence of
finite unions of blocks exhausting the plane. Let G_n be Λ_n with all exposed terminals of Λ_n that also belong to
blocks outside Λ_n identified into one vertex z_n. Then P(o ↔ z_n in G_n) is the probability that o is joined inside
Λ_n to the outer boundary of Λ_n. These probabilities decrease to θ(o) = P(o lies in an infinite cluster), for kagome
and for martini alike: a finite cluster is eventually interior, and an infinite cluster crosses every Λ_n. By §2,
θ_K(p) ≥ θ_M(s,t) for the certified (p,s,t). Since F(s,t) > 0, the martini model has an infinite cluster a.s., and by
finite energy θ_M(s,t) > 0 at every vertex. Hence θ_K(p) > 0 and p_c ≤ p.

**Strict inequality.** Each of the finitely many quantities R_K(η,A,B) − R_M(η,A,B) is a polynomial in p. Their
minimum is strictly positive at p = 21019/40000, so it stays positive at some p' < p with the same (s,t). Hence
p_c ≤ p' < 21019/40000.

## 4. The certificate (machine-checked)

| quantity | value |
|---|---|
| p (kagome) | 21019/40000 = 0.525475 |
| s (martini arms) | 64597/80000 = 0.8074625 |
| t (martini triangle) | 524989/1000000 = 0.524989 |
| F(s,t) | 36442274913727301356600737/256000000000000000000000000000000 ≈ +1.4235e-7 > 0 |
| block support | 9,333 partitions of the 10 exposed terminals |
| exterior partitions / events | 115,975 / 1,146,931 (all set partitions; the 16,796 non-crossing ones give 218,790 events and the same minimum) |
| minimum of R_K − R_M | ≈ +7.531337e-6 (exact fraction printed by the checker) |
| binding event | η = {A.1,A.2,A.3} \| {A.4,A.5,B.4,B.5,B.0,B.1,B.2}, i.e. join the first three terminals to the other seven |

Controls, also in `certificate.json`:

* #221's 1-cell witnesses are reproduced exactly: upper minimum 1.29538148e-7, lower 1.10482068305e-5, 856 events each.
* The same (p,s,t) with a single cell fails, so the 2-cell block is what makes the improvement.
* A 2-cell block at p = 0.52546 with the best s fails.

## 5. What is and is not proved by machine

Machine-checked in exact integer arithmetic: the cell laws (2^18 configurations each), the block laws, the sign of
F, and every two-terminal inequality. The independent re-implementation agrees on the exact minimum. It builds the
cells from kagome coordinates and takes the terminal order from angles. It decides connectivity by bitmask closure
rather than label merging, and it re-derives F from the generator.

Written argument: §§1–3. This is the #221 argument with the region enlarged; we re-derived it rather than citing it.

Cited, not re-proved: the martini phase criterion (F > 0 implies supercritical), from Scullard–Ziff via WYH 2015 §2,
made rigorous by Bollobás and Riordan (2010), Corollary 2.3 (p_ABC > p_∅ implies percolation, and F = p_ABC − p_∅).

No human expert has reviewed this.

## 6. Remark: the lower bound does not move with 2-cell blocks

The 2-cell block does not raise the lower bound. A float optimisation over s on the critical curve gives the same
optimal margin for one cell and for two cells at the frontier: −8.8133e-6 at p = 0.52369 and −2.9391e-5 at
p = 0.5237. Both lower limits are therefore ≈ 0.523685. (Below the frontier the 2-cell minimum can be smaller; at #221's
lower witness it is 6.94e-6 instead of 1.10e-5, but still positive.) The binding events at the frontier are 1-cell
events in which all six tips are singletons. Each such event reappears unchanged in any block containing a *leaf* cell (a cell attached to the rest
through one shared tip): taking the rest of the block's exposed terminals as singletons makes it a dead end. This
leaf-cell argument is not ours: the docstring of #221's `rigorous/leaf_screen.py` states it, for full domination. We
apply it to the two-terminal criterion. Larger
regions can only help the lower side if they have no leaf cell, such as a triangle of three cells. Even then the change
is second order.
