# Problem 40 (`wall-transport-branching`) Work Log

## Round 1 — Spectral-Element Adjoint Solver, Calibration & Arb Continuum Certifier (2026-12-01)
1. Verified exact domain ($H=1$, $\Delta T=1$, unit diffusivity), no-slip/zero-flux boundary conditions, enstrophy constraint $\langle |\Delta\psi|^2 \rangle = \mathrm{Pe}^2$, and dual variational lower-bound principle against Alben (2023, `arXiv:2303.16324`), Souza–Tobasco–Doering (`arXiv:1908.02896`), and the setup review PDF.
2. Independently reproduced Alben's simple-roll calibrations within 0.2%: $\mathrm{Nu} = 346.682$ at $\mathrm{Pe}=10^6$ (ref `346`) and $\mathrm{Nu} = 1200.786$ at $\mathrm{Pe}=10^7$ (ref `1202`).
3. Built an element-eliminated spectral-element adjoint L-BFGS optimizer (peak RAM ~228–278 MB) and an exact Arb-interval dual-lower/primal-upper continuum certifier.
4. Achieved Round-1 Arb-certified continuum enclosures `[364.211250, 364.211256]` at $\mathrm{Pe}=10^6$ and `[1359.996982, 1360.000368]` at $\mathrm{Pe}=10^7$.

## Round 2 — Additional Outer-Tip Splitting & Fine-Grid Refinement (2026-12-02)
1. Tested deeper multi-generation tip splits, period-doubled/tripled continuation (rejecting coarse-grid false positives via doubled-resolution certification), and symmetry-breaking perturbations.
2. Strictly improved both flows so their Round-2 Arb-certified lower bounds exceed their Round-1 upper bounds:
   - $\mathrm{Pe}=10^6$: `[364.266975, 364.266979]` (+0.0557 over R1, +2.267 / +0.626% over Alben `362`).
   - $\mathrm{Pe}=10^7$: `[1364.552294, 1364.563172]` (+4.555 over R1, +10.952 / +0.809% over Alben `1353.6`).
3. Verified both winning flows at doubled horizontal and vertical resolution with Arb intervals (peak RSS 489 MB; output in `check_output.txt`).
