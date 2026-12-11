# Evidence for PC-934 challenge

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/550

Verified 2026-12-10 by opening https://arxiv.org/abs/2612.09960 and the full text at https://arxiv.org/html/2612.09960.

- Title: The minimal spanning forest is disconnected in high dimensions
- Authors: Tianyi Bai, Chenlin Gu, Yuval Peres
- Submitted: 6 Dec 2026 (v1), math.PR
- Abstract (verbatim): "We prove that the minimal spanning forest has infinitely many components almost surely on the nearest-neighbor lattice $\mathbb Z^d$ for $d\ge 11$ and on sufficiently spread-out lattices for $d\ge 7$. In both settings, the probability that two vertices at distance $r$ belong to the same tree is of order $r^{6-d}$, and the probability that invasion percolation from one vertex visits the other is of order $r^{4-d}$. More generally, for the finite-range models considered here in $d>6$, these conclusions follow whenever the critical Bernoulli percolation two-point function is of order $r^{2-d}$."
- Theorem 1.1 (verbatim, from HTML): "1. For every d ≥ 11, on the nearest-neighbor lattice G_d(1) = ℤ^d, F has infinitely many components almost surely. 2. For every d ≥ 7, there is R_0(d) < ∞ such that, on G_d(R) for every R ≥ R_0(d), F has infinitely many components almost surely. In both cases, uniformly in x ∈ ℤ^d, g(x) ≍ (1+|x|)^{4−d}, τ_F(x) ≍ (1+|x|)^{6−d}"
- Scope caveat (verbatim): "For the nearest-neighbor lattice in dimensions 7 ≤ d ≤ 10, the conclusions of Theorem 1.2 remain conditional on (MF)."
- Proof of Thm 1.1 (verbatim): "For nearest-neighbor percolation, Fitzner and van der Hofstad [13, Theorem 1.4] give (MF) for every d ≥ 11."

Catalog statement being challenged (PC-934, checked 2026-11-30): "For no d >= 3 has it been proved that the MSF is connected, and for no d has it been proved disconnected. As of Newman-Tassion-Wu (2017), even whether the number of trees is a.s. 1 or a.s. infinite was open."

Related entries: PC-2251 (dichotomy; now settled as N = ∞ for nearest-neighbour d ≥ 11), PC-660 (d = 3; unaffected).
