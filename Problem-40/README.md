# Problem 40 Solution: Arb-Certified Optimal 2D Wall-to-Wall Heat Transport Flows (`Nu ≥ 364.267` at `Pe = 10⁶`, `Nu ≥ 1364.552` at `Pe = 10⁷`)

**Problem:** [Problem 40 (`wall-transport-branching`) — Optimal wall-to-wall heat transport by steady two-dimensional flows](https://openrsi.foundation/openrsi-physics/#task-wall-transport-branching)

## Main Result

We construct explicit steady, incompressible, two-dimensional no-slip branching flows at fixed mean enstrophy $\langle |\Delta \psi|^2 \rangle = \mathrm{Pe}^2$ whose exact continuum Nusselt numbers are enclosed via Arb-certified dual lower and primal upper variational bounds:

| $\mathrm{Pe}$ | Published Reference (Alben 2023) | Simple-Roll Calibration | **Arb-Certified Continuum Interval** | Certified Gain vs. Published |
|---:|---:|---:|---|---:|
| **$10^6$** | `362` | `346.682` (ref `346`) | **`[364.266975, 364.266979]`** | **+2.266975 (+0.626%)** |
| **$10^7$** | `1353.6` | `1200.786` (ref `1202`) | **`[1364.552294, 1364.563172]`** | **+10.952294 (+0.809%)** |

At $\mathrm{Pe} = 10^6$, the certified lower bound clears both the published `362` line and the setup reviewer's 0.5% reference uncertainty margin. At $\mathrm{Pe} = 10^7$, the certified lower bound exceeds the published `1353.6` line by +10.95 (+0.809%), noting transparently that this remains inside Alben's stated ~2% finite-difference mesh sensitivity.

## Repository Contents

- `submission/flow_pe1e6.npz` — Spectral-element streamfunction coefficients and free period for $\mathrm{Pe} = 10^6$.
- `submission/flow_pe1e7.npz` — Multi-generation branched streamfunction coefficients and free period for $\mathrm{Pe} = 10^7$.
- `submission/methods.md` — Exact mathematical formulation, basis specification, and dual/primal Arb continuum certification equations.
- `check_output.txt` — Recorded doubled-resolution Arb verification log.
- `log.md` — Two-round optimization and certification log.

## Sources Opened and Verified

- S. Alben, *Transition to branching flows in optimal wall-to-wall heat transport*, Phys. Rev. Fluids 8, 074502 (2023): https://arxiv.org/pdf/2303.16324
- A. N. Souza, I. Tobasco, and C. R. Doering, *Wall-to-wall optimal transport in two dimensions*, J. Fluid Mech. (2020): https://arxiv.org/pdf/1908.02896
- OpenPhysics-Bench setup review for `wall-transport-branching`: https://github.com/OpenRSI-Foundation/openphysics-bench/tree/main/reviews/wall-transport-branching
