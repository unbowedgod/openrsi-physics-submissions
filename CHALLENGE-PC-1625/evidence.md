# Evidence: PC-1625

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/557

Catalog (fetched 2026-12-10): status "open", checked 2026-11-30. Sources: posed arXiv 2407.07534; progress arXiv 2610.13975.

Statement: lattices with shortest nonzero vector of length two; tiles D containing a radius-one ball; minimize perimeter of D, then over Λ; "Competitors may have nonconvex boundaries."

arXiv:2610.13975, Cesaroni & Novaga, "The rhombic dodecahedral conjecture", submitted 19 Sep 2026. Abstract (verbatim):
> "We prove that every three-dimensional parallelohedron $P$ satisfies $\mathcal H^2(\partial P)\ge 12\sqrt2\,r(P)^2$, where $r(P)$ is the inradius of $P$, with equality if and only if $P$ is similar to the regular rhombic dodecahedron."

Why this is partial progress: convex lattice tiles are parallelohedra, a tile containing a unit ball has inradius ≥ 1, and the regular rhombic dodecahedron of inradius 1 is the FCC Voronoi cell with nearest-neighbour distance 2. So the convex case of the conjecture holds. The catalog already lists the paper but keeps status "open", which is inconsistent with its own definition of "partially_resolved". Nonconvex tiles remain open.
