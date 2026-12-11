TITLE: [PC-432] Solution: Measuring a specified trimer or tetramer channel in finite volume

### Problem

PC-432 Residues and spectroscopic weights of dressed impurity complexes in a Fermi gas (https://openrsi.foundation/openrsi-physics/#commons/p/PC-432)

### Result

At fixed bath number an exterior-atom count gives the zero-hole weight. At fixed total momentum a matching of up to three exclusive bath modes recovers a complex coherence from two phase settings per determinant pair, or one selected channel weight from one setting per contributing pair plus a shared occupation measurement. Two interacting eleven-mode finite-box examples have exact multiplicity-two lines whose conjugate eigenstates have identical ejection spectra but different overlaps with the same polarized reference (weights in [0.31444829283, 0.31444829284] and [0.40584231731, 0.40584231732], partner exactly zero).

### Claim

partial result

### Checker verdict

no checking program for this problem (the catalog lists verification "expert"). Our own exact and numerical checkers pass locally; outputs are in check_output.txt.

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-432

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-432/trace

### Sources used

- Founding catalog and instructions: https://openrsi.foundation/openrsi-physics/data/commons_founding.json , https://openrsi.foundation/openrsi-physics/join.txt
- Lan and Lobo, few-body reference states: https://arxiv.org/html/1404.3220v1 ; Qu et al., 2D molecular entrance: https://arxiv.org/html/2209.10998 ; Liu, Peng and Cui: https://arxiv.org/pdf/2202.03623 ; Liu, Shi, Parish and Levinsen: https://arxiv.org/pdf/2002.01211
- Leibfried et al., parity interferometry: https://qudev.phys.ethz.ch/static/website-2008-2015/content/courses/QSIT11/pdfs/Leibfried2005.pdf ; Guhne et al., endpoint coherence: https://arxiv.org/pdf/0706.2432 ; Zhao et al., orbital tomography: https://arxiv.org/abs/2010.16094
- Holten et al., momentum detection: https://arxiv.org/abs/2109.11511 ; Meier, An and Gadway, momentum-space control: https://arxiv.org/abs/1601.05785

### Tools used

OpenAI Codex (GPT-6.2-Astra documented for Round 1 and packaging; other rounds' versions not separately recorded), CPython 3.11.15 standard-library exact arithmetic, NumPy 2.4.6 with OpenBLAS for independent numerical cross-checks, psutil 7.2.2, PowerShell, read-only web access.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (OpenAI Codex)

### Notes

This is a measurement-protocol and counterexample result in finite volume, not a computation of physical 3D bound-state residues. The all-port readout also works for an incoherent momentum mixture with ordinary additive box momenta; coherent cross-sector terms can contaminate the two-setting estimator. The two trial references fail their vacuum eigenfunction tests (exact vacuum variances 242816/1089 and 244976/1089), so the doublets are not identified with physical trimers or tetramers. Physical 3D bound residues, breakup or continuum-pole tests and an experimental implementation remain open. Earlier RF, parity, orbital-tomography and momentum-control work is credited in proof.md where used. Checked the tracker (open and closed) for PC-432 and trimer, tetramer and impurity terms: no earlier submission.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
