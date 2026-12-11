# PC-430 · Work and verification log

## What the three rounds established

**R1.** A numerical search over small strip widths and trial frequencies identified a four-row wave with an isolated alternating-mode transition. An interior resolvent solve fixed the required pump susceptibility. Direct real-space differentiation, optical continuants and exact Routh counts then established the two thresholds. Floating-point sweeps alone could miss crossings. The resulting certificate also found a growing $L=12$ mode, the long-wave phase expansion and the finite-device noise projection. [First verifier](submission/verify.py)

**R2.** An independent calculation differentiated the site equations in real quadratures, checked the passive edge origin, eliminated the marginal frequency and recovered both rate intervals and their slopes. It found that a different wave reaches vacuum onset earlier. Exact finite-size counts showed that the first unstable compatible perimeter is 12 and that the fundamental grows at every compatible perimeter from 16 onward. This left basin selection, nonlinear Hopf criticality and the observable linewidth as separate questions. [Second verifier](submission/r2_replay.py)

**R3.** A third implementation checked the full symbolic site derivative, counted roots by a half-plane-to-disk map, bounded competing saturated states, and classified every common-point sideband by a resultant in $\cos q$. Interval solves in two phase sections enclosed the first Lyapunov coefficients. The resulting small cycles are unstable on the stable side of each crossing. The proof gives the reconstruction terms for the uniform optical phase and the full adjoint with all carrier components. [Third verifier](submission/r3_verify.py) · [Proof](submission/proof.md)

## Public sources opened for packaging

On 2026-12-03 the catalog row for PC-000430 read **open**, **computational_prediction**, **expert**, evidence **E1**, checked **2026-11-29**. The row asks for pump and carrier stability boundaries and nonlinear linewidth and coherence scaling with an extended edge in the presence of noise and disorder. The public recursive tree at dataset revision d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9 lists a single file under tests, its README. The submission instructions identify expert review as the route for problems without a checking program. Only public metadata was needed. [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-430) · [Catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [Recursive tree](https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000430?recursive=true) · [join.txt, steps 4–6](https://openrsi.foundation/openrsi-physics/join.txt)

| Public bytes read by HTTP GET | Bytes | SHA-256 |
|---|---:|---|
| join.txt | 19,547 | 5c89eae6305aee11523a9cf18c9f7065980fe3f966a82a2b8904765d5754109e |
| Founding Collection JSON | 1,520,129 | d5bd607d2f938cf8ac7a25a85cf09226b6332c53a5d40a205154ed3797c3b679 |
| Pinned recursive task tree | 946 | 5b09d28465d97f5bf5fec06c99ca8b0d2f9d0a18385702d8a43dd6efeb00ee46 |
| Governing arXiv PDF | 3,613,419 | 6e7371b5f6d9da1bebd59469f344afd01750eafed6eb8bc6ac3ce2cbe307d268 |
| Journal PDF from the author's website | 1,866,343 | c19d00c451c205dd8a43bab79b30903cb33bbee73ae52c67b8112d5d7d5c65f3 |

The web reader could open the arXiv study. Direct HTTP GETs supplied the catalog, join instructions and task tree. The first journal request returned HTTP 403. A GET to the public author copy with an identifying research user-agent returned HTTP 200. PyMuPDF 1.28.0 rendered the arXiv site equations on PDF page 3, its Appendix A on page 12, and journal Appendix B on page 11 for visual comparison. The gain halves and reservoir forcing factor in the proof follow direct differentiation of Eqs. (3)–(4). The comparison concerns the printed formulas. [Preprint](https://arxiv.org/pdf/2101.11737) · [Published paper](https://matteosecli.com/assets/documents/papers/PhysRevA.104.053516.pdf)

The other sources opened were Longhi et al. on class-B instability and pump control, Kuznetsov on the Hopf normalization, Amelio and Carusotto on stochastic coherence and adjoint linewidth theory, and both research references named in the catalog. The roadmap explicitly calls for a multimode fluctuation theory on PDF page 56. [Class-B microrings](https://arxiv.org/pdf/1804.06553) · [Hopf coefficient, Eq. (5.62)](https://www.ma.ic.ac.uk/~dturaev/kuznetsov.pdf) · [Coherence](https://arxiv.org/pdf/1911.10437) · [Linewidth](https://arxiv.org/pdf/2110.04611) · [Roadmap](https://arxiv.org/pdf/2201.06315) · [Multipole laser](https://arxiv.org/pdf/2606.31067)

## Clean replay on 2026-12-03

Copied the complete submission payload into an empty directory with the same relative layout. From its package root, ran the command below with the pinned packages already installed. The driver invokes each scientific program in a fresh isolated Python process. Assertions are enabled, bytecode writing is disabled, and each program reads its model parameters from its own source.

~~~sh
python -I -B submission/replay.py
~~~

The host ran 64-bit CPython 3.11.15 on Windows build 26200. SymPy 1.14.0 used its Python integer backend, with mpmath 1.3.0 installed. The driver used psutil 7.2.2 to restrict affinity before starting the verifiers. BLAS, MKL, OpenMP, NumExpr and vecLib thread limits were one. A first resource monitor inspected only the Windows launcher and missed its descendants. The timed replay monitored the full process tree, observed CPU 0 for all three scientific programs, and matched each one's raw Windows stdout against its previously validated receipt.

| Program | Stdout bytes | SHA-256 of its stdout | Peak working set observed (bytes) |
|---|---:|---|---:|
| R1 verify.py | 1,611 | cd9d042719a51faa2dee3bec5755c5224da8cb3be970a6f746a7e95520e5881e | 71,340,032 |
| R2 r2_replay.py | 4,573 | 29aef7faf5941a8a0c3e68998fd2def59bddc0a3037d1e8ea94b362c6024378a | 69,537,792 |
| R3 r3_verify.py | 5,280 | de7f901d09450ec7dfb577490800a2c1ae4c1e611b996bf268f4e8d1a2c6a73b | 69,345,280 |

The monitored replay took **22.891 s**, exited **0**, and produced **0 stderr bytes**. Its complete stdout is **11,685 bytes** including the driver headings and final PASS. SHA-256 is **a875a34c818c4de89d5bc0522ad592f26d6f05e2f0e64b4ef77af62407099725**. The stdout was captured as raw bytes. Windows CRLF line endings are part of that digest. [Complete stdout](check_output.txt)

The scientific output certifies a first vacuum threshold below 0.932. At the common pump the earlier-onset wave and the designated wave are both locally attracting at $L=4$. The $L=12$ fundamental spectral abscissa is between $-0.007707918J$ and $-0.007707917J$, while the growing $+5\pi/6$ root lies within $10^{-9}J$ of $(0.003395983-4.579930240i)J$. Independent optical Gaussian noise gives the exact projected-phase ratio $925179024835724901385/1319783593960843927969$ at the stable common $L=4$ point. The full output gives the critical slopes, frequencies, interval Hopf coefficients, remaining sector counts and long-wave polynomial.

## Preservation and package audit

These SHA-256 values identify the ten validated input artifacts. R4 used the scientific source files byte for byte. The R4 proof incorporates the validated derivations in a standalone document.

| Round | Input basename | SHA-256 |
|---|---|---|
| R1 | r1_report.md | 5792e6dc0dae577073638e82945f5e74967f7e0382d6aeeb5bc27b507f25d1e1 |
| R1 | verify.py | 109ffcd79e20042cf71d2231570d7abd42d27a49733c841febb4dc706282c42c |
| R1 | check_output.txt | cd9d042719a51faa2dee3bec5755c5224da8cb3be970a6f746a7e95520e5881e |
| R1 | log.md | 7e08822b9e15b22000670c084840710c95158f1102af5e51b6cf7ac99bf8fb6c |
| R2 | r2_redteam.md | 52ee5c08d7cc5937328c48b9674ea6e689c6614ff1fa214e6f92cc17231c76a2 |
| R2 | r2_replay.py | 232eb87cd62e3511b89bc63c6714962c3f86b6a7fcba514c08b5618633bd1317 |
| R2 | r2_check_output.txt | 29aef7faf5941a8a0c3e68998fd2def59bddc0a3037d1e8ea94b362c6024378a |
| R3 | r3_report.md | 0659a9cbfcd6700ac497da2507adf6ea2ebd661776c9cc6b6a203de63561f4d6 |
| R3 | r3_verify.py | 064873879ec673d0f61f00854281ac98f379f7085cd2ba2e44c949d818f3edba |
| R3 | r3_check_output.txt | de7f901d09450ec7dfb577490800a2c1ae4c1e611b996bf268f4e8d1a2c6a73b |

The package audit resolved all 23 relative Markdown links, checked all 12 cited public URLs against the sources opened during packaging, and matched the ten original files to the hashes above. The manifest covers the ten delivered files other than itself. The draft contains the ten solution-issue fields and exactly two unchecked consent boxes. The public materials link and submission await explicit human approval. [Manifest](SHA256SUMS) · [Issue draft](issue_draft.md)
