# Evidence: PC-913

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/553

Catalog (fetched 2026-12-10): status "open", checked 2026-11-30. Sources: posed arXiv 2407.07534 (Mathematika 2025); restated as open arXiv 2609.02384.

Statement asks for the minimal boundary area over all lattices and all unit-volume measurable fundamental domains E ("E need not be convex or polyhedral"), and whether Kelvin's cell is the minimizer.

1. arXiv:2609.00997, Hales & Song, "The Truncated Octahedral Conjecture", submitted 1 Sep 2026, v2 11 Sep 2026. Abstract (verbatim):
> "Among three-dimensional parallelohedra of fixed volume, the Archimedean truncated octahedron uniquely minimizes surface area, affirming a conjecture of K. Bezdek from 2006. The final scalar inequality is verified by an exact computer-assisted certificate."

2. arXiv:2609.02384, Cesaroni & Novaga, submitted 2 Sep 2026, v2 9 Sep 2026. Abstract (verbatim):
> "We prove that the regular truncated octahedron uniquely minimizes surface area among all parallelohedra of fixed volume. Equivalently, every three-dimensional parallelohedron $P$ satisfies $\frac{\mathcal H^2(\partial P)}{|P|^{2/3}} \ge \frac{3(1+2\sqrt3)}{4^{2/3}}$, with equality if and only if $P$ is similar to the regular truncated octahedron."

Why this is partial progress on PC-913: convex lattice tiles of R^3 are exactly the parallelohedra (Minkowski–Venkov–McMullen; standard background, not re-checked here), so both papers settle the convex sub-class of the stated problem. They do not settle it in full: Kelvin's curved cell has less area than the flat truncated octahedron, and the problem allows nonconvex cells.
