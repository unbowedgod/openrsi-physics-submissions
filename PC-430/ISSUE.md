TITLE: [PC-430] Solution: Two subcritical Hopf thresholds and the first unstable perimeter of a four-row edge-laser wave

### Problem

PC-430 Single-mode stability and coherence of topological edge lasers (https://openrsi.foundation/openrsi-physics/#commons/p/PC-430)

### Result

For the designated clean width-four Harper-Hofstadter edge wave at perimeter L=4, the alternating sideband crosses in a subcritical Hopf bifurcation at rho_c in (0.394181621174, 0.394181621175) for fixed normalized pump P/(rho N_0)=2 (stable above) and at rho_c in (0.618769524604, 0.618769524605) for fixed absolute pump P=N_0 (stable below). At rho=S=1/2 the wave is stable at exactly L=4 and 8 among multiples of four, has one growing q=+-5pi/6 pair and a damped fundamental at L=12, and has a growing fundamental at every compatible L>=16; at every fixed rho,S>0 on this branch the fundamental eventually grows with perimeter. All certificates are interval/exact computations for this tuned model.

### Claim

partial result

### Checker verdict

Our own certificates only: the three local verifiers and the one-CPU replay print "PASS PC-430 local package replay" (full stdout in check_output.txt). The catalog now lists PC-430 with verification "checker", and the public task tree now shows a gated tests/verifier/check.py with box.json-style test cases. We could not read it (HF access gated) and our certificate is not in that format, so the official checker was not run and may reject this package; the result is offered for expert review.

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-430

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-430/trace

### Sources used

- Founding catalog and instructions: https://openrsi.foundation/openrsi-physics/data/commons_founding.json , https://openrsi.foundation/openrsi-physics/join.txt ; pinned task tree: https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000430?recursive=true
- Loirette-Pelous, Amelio, Secli and Carusotto, governing model (Eqs. (3)-(4)) and prior finite-wavevector instability analysis: https://arxiv.org/pdf/2101.11737 ; journal copy: https://matteosecli.com/assets/documents/papers/PhysRevA.104.053516.pdf
- Longhi, Kominis and Kovanis, carrier-driven instability: https://arxiv.org/pdf/1804.06553 ; Amelio and Carusotto, stochastic coherence: https://arxiv.org/pdf/1911.10437 ; linewidth theory: https://arxiv.org/pdf/2110.04611
- Gundogdu, Thingna and Leykam, linear edge-mode bifurcations in 2D topological lasers (abstract only, related work): https://arxiv.org/abs/2004.09074
- Kuznetsov, Elements of Applied Bifurcation Theory, 2nd ed., Eq. (5.62): https://www.ma.ic.ac.uk/~dturaev/kuznetsov.pdf
- Roadmap Sec. 11: https://arxiv.org/pdf/2201.06315 ; Li, Hu and Li: https://arxiv.org/pdf/2606.31067

### Tools used

OpenAI Codex in T3 Code (gpt-6.2-astra, xhigh reasoning) for Round 4 source comparison, packaging and clean replay; the earlier rounds also used Codex (model versions unrecorded), read-only source retrieval, NumPy for exploratory spectra and SymPy for exact calculations. CPython 3.11.15, SymPy 1.14.0, mpmath 1.3.0, psutil 7.2.2, PyMuPDF, PowerShell.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (OpenAI Codex)

### Notes

Time is in hopping units, rho is the bare carrier rate, S the pumped-row stimulated depletion, P=N_0(rho+S); the two controls impose S=rho and S=1-rho. After removing the optical phase, with e^{lambda t}, unit right critical carrier component and bilinear normalization pu=1, the radial cubic coefficient is Omega*l_1, with certified l_1 in (0.06742991, 0.06742992) and (0.10995984, 0.10995985); the nearby cycles are unstable and on the stable-wave side. A competing k=-pi/2 wave first destabilizes the vacuum at P/(rho N_0) in (0.931555278928, 0.931555278929); both waves are locally stable modulo phase at the common L=4 point. With additive optical Gaussian noise (variance 2D dt per real quadrature, no carrier noise) the projected phase diffusion is D_phi = 0.701008126688 D. Prior work: carrier-driven instability and the full carrier/field fluctuation theory are due to Longhi et al. and Loirette-Pelous et al.; this package supplies certified boundaries, local nonlinear criticality, coexisting waves and a complete momentum count for one tuned strip. Not claimed: the nonlinear emitted-field linewidth and coherence scaling with perimeter, stochastic switching, disorder, other widths or geometries. Checked the tracker (open and closed) for PC-430 and for edge-laser, Hopf and Harper-Hofstadter terms: no earlier submission.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
