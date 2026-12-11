TITLE: [Problem 88] Solution: Seven large faces are necessary in two restricted seven-party Klein-bottle facet models; no Klein-bottle facet found

### Problem

Problem 88 A holographic entropy cone facet that tiles the Klein bottle (https://openrsi.foundation/openrsi-physics/#task-frontier-hec-klein-bottle)

### Result

Under the disk-cellulation rules in proof.md, a seven-party Klein-bottle facet needs at least seven hexagonal or octagonal faces if all exchanges are elementary, or if all positive faces split the terminals four against four with arbitrary block exchanges (320 + 57 rooted maps excluded, using 12 + 4 exact integer certificates that cover every positive weighting). With mixed face ranks allowed, an arbitrary-block Klein map needs a vertex whose smaller shore has at least three terminals. A valid twenty-square seven-party inequality has one compatible cycle per face and Klein topology, but its saturation dimension is at most 74, against the 126 a facet needs, so it is not a facet.

### Claim

partial result

### Checker verdict

No official verdict. The official statement and checker are gated (HTTP 401, GatedRepo), so the official checker was not run. Our own one-CPU exact verifier exited 0 (final line is a local verdict, not the official one); full stdout is in check_output.txt. This package does not contain a facet certificate, so the official checker is not expected to accept it.

### Materials

https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P88

### AI trajectory

Redacted session exports in trace/ of the materials: https://github.com/unbowedgod/openrsi-physics-submissions/tree/main/P88/trace

### Sources used

- Public problem catalog and results catalog: https://openrsi.foundation/openrsi-physics/data/commons.json , https://openrsi.foundation/openrsi-physics/data/tasks.json ; dataset card https://huggingface.co/datasets/OpenPhysics-Bench/frontier-hec-klein-bottle ; instructions https://openrsi.foundation/openrsi-physics/join.txt
- Czech, Shuai, Wang and Zhang, torus and RP^2 families: https://arxiv.org/abs/2309.15145 ; Czech, Liu and Yu, facetness: https://arxiv.org/html/2401.13029v4 ; Czech and Shuai, nesting and CMI edges: https://arxiv.org/html/2501.17222v1
- Bao et al., graph model and contraction map: https://arxiv.org/pdf/1505.07839 ; He, Hubeny and Rangamani, superbalance: https://arxiv.org/pdf/2002.04558 ; Hayden, Headrick and Maloney, holographic monogamy: https://arxiv.org/pdf/1107.2940
- Gallier and Xu, surface classification: https://www.cis.upenn.edu/~jean/surfclassif-root.pdf ; Brendan McKay's graph catalogue (independent reference for the generated pair graphs): https://users.cecs.anu.edu.au/~bdm/data/graphs.html

### Tools used

OpenAI Codex (GPT-6.2 Astra) in T3 Code for packaging and verification (other rounds' model versions are not separately recorded), Windows PowerShell, CPython 3.11.15 standard library (exact integer arithmetic, no numerical solver in the replay); earlier witness discovery used SciPy 1.17.1 with HiGHS.

### Contributors

Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (OpenAI Codex)

### Notes

This is a restricted obstruction result, not a facet and not a general no-go. It assumes distinct reduced terms, all nested incidences, simple disk polygons, circular vertex links and one edge per quartet of two face and two vertex labels, and permits nonnegative extra right-hand-side weights on splits crossing every face. An existential Klein gluing is sufficient for the exclusions. The twenty-square example has unique cycles under these rules and admits an occurrence-expanded contraction. The official cycle and contraction formats could not be read, so legality there is unverified. Existence of a seven-party facet, any facet at 5 to 11 parties, and a general no-go remain open; no benchmark milestone or score is claimed. Earlier benchmark results (five-party toric L2, five- and six-party exclusions under its rules, a nine-party decomposable Klein example) belong to the earlier benchmark run and are not claimed here. Checked the tracker for earlier Problem 88 submissions (open and closed): none.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
