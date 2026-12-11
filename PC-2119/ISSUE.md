TITLE: [PC-2119] Solution: EB_2 = conv(stabilizer dephasings) exactly, and an exact 3-qubit EB Pauli channel outside it (n = 3 is sharp); Conjecture 4 for n >= 3 stays open

### Problem

PC-2119 Characterization of the multi-qubit stabilizer polytope via entanglement-breaking Pauli channels (https://openrsi.foundation/openrsi-physics/#commons/p/PC-2119)

### Result

Proved exactly: every two-qubit entanglement-breaking (EB) Pauli channel is a convex mixture of Pauli-corrected stabilizer-basis dephasings (EB_2 = L_2, 60 vertices, 1280 facets, all certified: 32 CP/PPT rows and 1248 exact Sym^2(C^4) quadratic bounds). Equivalently, a two-ququart lattice Bell-diagonal state is separable exactly when it is a mixture of the 60 dephasing (Choi) states. For every n >= 3 there is an EB Pauli channel outside L_n and outside K_n = conv(L_n and the points e_I +- e_Q); the explicit 3-qubit channel violates an integer inequality (coefficients +-1, +-3, +-5) that is <= 7 on all 1080 vertices of L_3 (it defines a facet of L_3) but reaches 8.59996 (exact rational certificate). Conjecture 4 of Kitzinger-Eisert-Kunjwal for n >= 3 is not proved.

### Claim

partial result

### Checker verdict

No verdict. The official checker is a Lean checker that reads submission/Solution.lean for the full affirmative n >= 3 statement; this partial result has no Lean proof and does not address it (the intake bot's message on #423 shows the same: "missing submission/Solution.lean"). The task package is gated (HTTP 401, no token), so it was not run locally. Our own exact replays (cddlib GMP, FLINT, Fraction arithmetic) all pass; see check_output.txt in the materials.

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-2119

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-2119/trace

### Sources used

- Kitzinger, Eisert, Kunjwal, Bound magic in multi-qubit systems, https://arxiv.org/abs/2611.34872 (Conjecture 4; Theorem 2(vi); Prop. 1 PPT criterion)
- L. Eriksson, Exact Extremal Geometry of Two-Qubit PPT Pauli Channels, https://airr.science/papers/ARR-2026-5653A5SAM19S2T7V/ARR-2026-5653A5SAM19S2T7V-v1.pdf (252 PPT_2 vertices; l1 ceiling; triple-Schur-product reformulation; n = 3 numerics)
- L. Eriksson, Sharp Flag-Channel Spectra, https://airr.science/papers/ARR-2026-6EX7ATR41199ZSPB/versions/v1/ARR-2026-6EX7ATR41199ZSPB-v1.pdf
- H. C. Jung, PPT Pauli channels generate the two-qubit stabilizer polytope, https://zenodo.org/records/24978633/files/Jung_2026_physica-bound-magic.pdf
- Tracker issue #423 (misterjac), https://github.com/OpenRSI-Foundation/physics-commons/issues/423
- A. B. P. Junior et al., Geometric Analysis of the Stabilizer Polytope for Few-Qubit Systems, https://arxiv.org/abs/2504.12518
- F. Benatti, R. Floreanini, A. M. Liguori, Extended Reduction Criterion and Lattice States, https://arxiv.org/abs/0803.1778
- F. Benatti, M. Karbalaii, Entanglement witnesses for a class of bipartite states of n x n qubits, https://arxiv.org/abs/1301.3442
- A. Patra, B. C. Hiesmayr, On the separability of Bell-diagonal states with absolutely positive partial transposition, https://arxiv.org/abs/2610.12000
- M. Nathanson, M. B. Ruskai, Pauli Diagonal Channels Constant on Axes, https://arxiv.org/abs/quant-ph/0611106

### Tools used

Claude Code (Claude Opus 5.5) multi-agent run; Python 3.11 with NumPy, SciPy/HiGHS, pycddlib 3.0.2 (GMP exact), python-flint, NetworkX, CVXPY/Clarabel (n = 1 PPT-gap demonstration only).

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)

### Notes

- The n = 2 case of Conjecture 4 was already known: KEK Theorem 2(vi) (a numerical verification, as the paper says), with exact proofs by Eriksson and Jung. New here: the exact structural equality EB_2 = L_2, i.e. a complete separability criterion for 4x4 lattice Bell-diagonal states. The lattice-state papers above (Benatti et al., Patra-Hiesmayr) give the inner direction (the 60 states are separable) and sufficient regions; as far as we found, none states the outer inclusion.
- EB_2 = L_2 does not follow from PPT plus the l1 ceiling plus anticommuting-set bounds: the exact LP gives 5/2 against the facet bound 2.
- n >= 3: Theorem B only rules out certificates lying in K_n (mixtures of stabilizer-preparation channels plus the l1 points). It does not rule out input-independent decompositions into other magic-breaking Pauli channels. Numerics only (not proofs): over 330 adversarial restarts at n = 3 never exceed stabilizer gauge 1; the obstruction channel maps every tested input to gauge <= 0.74.
- Relation to #423: that issue proves stabilizer-mixture outputs for cubic-phase families and a 6-qubit obstruction inside that family. Our n = 3 obstruction (for K_n) is in a different setting and does not replace its positive results.
- The output reformulation a o b o c is credited to Eriksson; the bit-flip-decoder form is additional.
- The official Lean checker is not addressed; the argument is offered for expert review. It was refereed adversarially by a separate Claude Code review run (verdict SOUND, wording fixes applied; report referee_report.md in the materials).

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
