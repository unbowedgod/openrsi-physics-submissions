# Problem 42 Solution: Exact Tree-Level Gluon Squared Matrix Element SLPs (`91` ops for 5g, `3,449` / `3,444` ops for 6g)

**Problem:** [Problem 42 (`gluon-amplitude-slp`) — Fewest arithmetic operations for the six-gluon squared matrix element](https://openrsi.foundation/openrsi-physics/#task-gluon-amplitude-slp)

## Main Result

We construct exact, strictly counted real scalar straight-line programs (SLPs using only `+`, `-`, `*`, `/`, unary `-`) for the SU(3) colour- and helicity-summed tree-level squared matrix elements of $gg \to ggg$ (5 gluons) and $gg \to gggg$ (6 gluons):

| Process & Input Regime | **This Submission** | Reference Line | Improvement vs. Reference | Gu–Krippendorf (`arXiv:2607.21629`) | Exact $\mathbb{F}_p$ Checks | 50-Digit Worst Rel. Error |
|---|---:|---:|---:|---:|---:|---:|
| **5 gluons, momenta only** (`submission/slp_5g.txt`) | **91** | 113 | **−22 (−19.5%)** | ≈86,036 | **202/202** | $< 10^{-45}$ |
| **6 gluons, momenta only** (`submission/slp_6g.txt`) | **3,449** | 4,323 | **−874 (−20.2%)** | ≈1,552,103 | **202/202** | $\le 2.12 \times 10^{-45}$ |
| **6 gluons, Weyl spinors** (`submission/slp_6g_spinors.txt`) | **3,444** | 4,323 | **−879 (−20.3%)** | ≈1,552,103 | **202/202** | $\le 2.12 \times 10^{-45}$ |

## Repository Contents

- `submission/slp_5g.txt` — 91-operation real scalar SLP for $gg \to ggg$ (momenta only).
- `submission/slp_6g.txt` — 3,449-operation real scalar SLP for $gg \to gggg$ (momenta only).
- `submission/slp_6g_spinors.txt` — 3,444-operation real scalar SLP for $gg \to gggg$ (Weyl spinor inputs).
- `submission/verify_slp.py`, `bg.cpp`, `colour.py`, `spinor_oracle.py` — Independent Berends–Giele and spinor-helicity verification suite (exact $\mathbb{F}_p$ + 50-digit `mpmath`).
- `check_output.txt` — Full recorded verification receipt.
- `log.md` — Two-round optimization and verification log.

## Reproduction

```bash
cd submission
python3 verify_slp.py --check 101 slp_5g.txt slp_6g.txt slp_6g_spinors.txt
```

## Sources Opened and Verified

- Y. Gu and S. Krippendorf, *arXiv:2607.21629v1* (July 2026), §5 and Appendix A: https://arxiv.org/html/2607.21629v1
- M. Mangano, S. Parke, and Z. Xu, *Duality and Multi-Gluon Scattering*, FERMILAB-PUB-87-052-T (1987), §4: https://lss.fnal.gov/archive/1987/pub/fermilab-pub-87-052-t.pdf
- Y.-X. Chen, Y.-J. Du, and B. Feng, *A Proof of the Explicit Minimal-basis Expansion of Tree Amplitudes in Gauge Field Theory*, arXiv:1101.0009, Eqs. (4.1)–(4.4): https://arxiv.org/pdf/1101.0009
- OpenPhysics-Bench setup review for `gluon-amplitude-slp`: https://github.com/OpenRSI-Foundation/openphysics-bench/tree/main/reviews/gluon-amplitude-slp
