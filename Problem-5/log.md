# Problem 5 (`hubbard-encoding-cost`) Work Log

## Round 1 — Single-Sheet Parity Reduction & Annealed Ternary-Tree Search (2026-12-01)
1. Verified the exact open 2D spinful Fermi–Hubbard counting convention (640 nonconstant terms for $8\times 8$, 2,688 for $16\times 16$) against the Problem 5 statement, setup review PDF, and Yang et al. (`arXiv:2604.17630v2`, Eq. 7, Eq. 20, Table S3). Checked `OpenRSI-Foundation/physics-commons` issues (0 prior submissions).
2. Implemented a decoupled single-sheet parity construction ($G_j \otimes I$ for spin $\uparrow$, $K \otimes G_j$ for spin $\downarrow$, where $K$ is the product of all $2L^2$ single-sheet Majoranas), reducing the full two-spin objective to exactly twice the single-sheet objective (hopping weight + $2\times$ number-bilinear weight).
3. Built a compiled C++17 optimizer combining Morton/Hilbert DP initialization, global ternary-tree simulated annealing, and connected-region local refinement. Achieved **2,108** ($8\times 8$, single-sheet 1,054) and **10,118** ($16\times 16$, single-sheet 5,059), beating the builder baselines (`2,127` / `10,336`) by 19 and 218.
4. Independently verified all 32,640 ($L=8$) and 523,776 ($L=16$) pairwise anticommutation relations and exact term counts; regenerated both tables byte for byte from fixed seeds.

## Round 2 — Spatial Perturbation, Joint Two-Spin & Unrestricted Clifford Polishing (2026-12-01)
1. Built an incremental bit-packed C++17 unrestricted Clifford optimizer (all 9 generalized 2-qubit CZ/CNOT equivalence classes per qubit pair + Majorana swaps) and spatially perturbed tree / joint two-spin search.
2. Improved **$16 \times 16$** by 6 additional points to **10,112** (single-sheet 5,056; hopping 8,172, number 970, onsite 970; also matched independently by unrestricted Clifford search).
3. At **$8 \times 8$**, full two-spin unrestricted Clifford optimization improved a joint tree from 2,109 to **2,108** (hopping 1,678, number 215, onsite 215), matching Round 1's best total weight with a distinct verified encoding.
4. Verified both final tables independently (`submission/verify_encoding.py`, output saved in `check_output.txt`) with zero errors and byte-for-byte deterministic replay.
