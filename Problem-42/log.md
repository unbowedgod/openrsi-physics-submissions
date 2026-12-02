# Problem 42 (`gluon-amplitude-slp`) Work Log

## Round 1 — Dual Oracles, 5-Gluon Symbolic Certificate & Baseline 6-Gluon SLP (2026-12-01)
1. Verified SU(3) colour conventions ($\operatorname{Tr}(T^a T^b) = \delta^{ab}/2$, all-outgoing momenta, signature `(+---)`, $g_s=1$) against Gu–Krippendorf (`arXiv:2607.21629v1`) and the setup review PDF. Checked `OpenRSI-Foundation/physics-commons` issues (0 prior submissions).
2. Built two independent ground-truth oracles: (A) full Cartesian Berends–Giele recursion in C++/GMP + exact SU(3) fundamental-trace colour matrix, and (B) spinor-helicity Parke–Taylor + 6-point BCFW NMHV + DDM/BCJ colour contraction. Verified exact agreement over $\mathbb{F}_p$ ($p = 10^9 + 7$) and to $< 10^{-46}$ at 50 decimal digits, plus exact Ward identities on every leg.
3. Reduced the 5-gluon momentum-only SLP to **103** real ops (beating the 113-op reference by 10 ops) with an exact symbolic 120-monomial proof matching Mangano–Parke–Xu §4.
4. Built initial 6-gluon momentum-only SLP at **6,090** real ops (BCJ metric 2,168 ops; NMHV 3,471 ops).

## Round 2 — NMHV Compression, Colour Metric Reduction & Global DAG Optimization (2026-12-02)
1. Slashed the 6-gluon NMHV block from **3,471 to 1,409 operations** (four independent orderings and five real coefficients per ordering covering every helicity) and cut the 6-gluon colour metric from **2,168 to 1,591 operations**.
2. Reduced the 6-gluon momentum-only SLP by **2,641 operations (−43.4%)** to **3,449 real operations** (beating the 4,323 reference by **874 ops / 20.2%**), and the Weyl-spinor 6-gluon SLP to **3,444 real operations** (−879 vs reference).
3. Further optimized the 5-gluon momentum-only SLP from 103 down to **91 real operations** (beating the 113 reference by **22 ops / 19.5%**).
4. Verified all three Round-2 SLPs with `verify_slp.py`: **202/202 exact $\mathbb{F}_p$ checks** and **101/101 50-digit `mpmath` checks** against independent Berends–Giele (worst relative error $2.12 \times 10^{-45}$); deterministic hash replay passed (`check_output.txt`).
