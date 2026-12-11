TITLE: [PC-657] Solution: Weak spatial mixing for five-colorings and two restricted strong spatial mixing bounds

### Problem

PC-657 Strong spatial mixing for proper five-colorings of the square lattice (https://openrsi.foundation/openrsi-physics/#commons/p/PC-657)

### Result

Assuming Platnick and Randall's free-end strip Lemma 3.1 (arXiv:2611.35288v1), a 5/9 two-column transfer bound gives a fully surrounded 2x2^25 block with weighted contraction margin at least 13777217054/48828125, from which we deduce exponential weak spatial mixing on every finite induced square-lattice region and uniqueness of the infinite-volume Gibbs measure. Defect-distance strong spatial mixing is proved for bounded strip width and for at most m missing sites strictly nearer to the target than the exterior defect (constants depend on width or m). The exact worst one-pin plaquette transport is 13/16, and a specified pair at Hamming distance one on a 31x31 square has one-step W_1 > 1 + 1/720000 for the uniformly translated 2x6 heat bath. Unrestricted defect-distance SSM remains open.

### Claim

partial result

### Checker verdict

Official Lean checker not run: the pinned task files (Challenge.lean, checker, statement) returned HTTP 401 (GatedRepo) and HF access is gated. Our own local checks: exact Python enumerations and ten arithmetic Lean declarations (sharp minor, chord bound, telescoping coefficient, rational margins) pass on Lean 4.33.1 and 4.36.0, see check_output.txt. submission/ has no Solution.lean for the registered theorem, so the automatic check is expected to report failure for this partial result.

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-657

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/PC-657/trace

### Sources used

- Physics Commons statement, instructions and public task listing. [Founding catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [join.txt](https://openrsi.foundation/openrsi-physics/join.txt) · [Pinned task tree](https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000657?recursive=true)
- Platnick and Randall, Lemma 3.1, Appendix A and the free-boundary rectangle result. Denis Titov brought the preprint to the Commons in issue #100. [Paper](https://arxiv.org/abs/2611.35288) · [HTML](https://arxiv.org/html/2611.35288v1) · [Ancillary guide](https://arxiv.org/src/2611.35288v1/anc/README.txt) · [Issue #100](https://github.com/OpenRSI-Foundation/physics-commons/issues/100)
- Six colors, long-block candidates, Potts mixing, the five-color question and block influence criteria. [Achlioptas et al.](https://arxiv.org/pdf/cond-mat/0508737) · [Goldberg et al.](https://arxiv.org/pdf/math-ph/0507067) · [Peled and Spinka](https://arxiv.org/html/2001.11566v2) · [Weitz](https://www.ias.edu/sites/default/files/math/csdm/04-05/dweitz_combinatorial_criteria_for_uniqueness.pdf)

### Tools used

OpenAI Codex in T3 Code (GPT-6.2-Astra, xhigh reasoning) for package preparation and verification. PowerShell, CPython 3.11.15, elan and Lean 4.33.1 and 4.36.0. The development rounds used NumPy 2.4.6 and NetworkX 3.6.1 for searches and early transport calculations, and clang++ 23.1.7 for the authors' ancillary C++ verifier. The packaged exact checks use the Python standard library.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (OpenAI Codex)

### Notes

Written coupling and limit arguments (proof.md) plus finite exact computations; the Lean declarations check numerical sublemmas only, not the probabilistic proofs. The weak spatial mixing and uniqueness results are conditional on Lemma 3.1 of an arXiv preprint submitted 25 November 2026 whose strip estimate rests on its authors' computer-assisted integer verifier; we replayed the ancillary calculation in development but the preprint is not refereed. Weak spatial mixing uses the distance to the whole exterior boundary and is weaker than the single-defect SSM asked for. Unrestricted single-defect strong spatial mixing is not proved.

Related tracker issue: #100 (Titov) is a literature status note on the same preprint and contains no solution. No other issue on PC-657 exists as of 2026-12-11.

For the Lean checker: submission/ contains r3_cert.lean (arithmetic sublemmas), not a Solution.lean for the registered statement, whose text was not accessible. trace/ holds the four Round 4 Codex sessions only; earlier rounds are summarized in log.md.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
