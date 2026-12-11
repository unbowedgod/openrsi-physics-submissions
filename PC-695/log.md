# PC-695 work log

3 December 2026. This log records the three research rounds and the local packaging run. The [proof](submission/proof.md) gives the mathematical argument in full. The [receipt](check_output.txt) contains the complete output of the distributed checkers.

## Round 1 · First estimates

The energy identity bounds the dissipation of the full tail when the first harmonic is the only unstable mode. It does not fix the amplitude of that first mode. Dividing a second-harmonic test by $|c_1|^2$ introduced a singularity. Normalizing instead by $|c_1|^2+|c_2|^2$ produced a Lipschitz transfer functional and the cap $211680/13931$ at $L=3/2$. Compactness on a rescaled circle and reduction to the center manifold gave the near-onset optimizer and the first two physical coefficients, $48$ and $-284$.

An initial floating-point search with mpmath located the steady wave near $L=1.19466854$. A 14-mode candidate rounded to a rational grid gave a contraction at the fixed length $59733427/50000000$. The rational calculation included all tail columns. The positive-frequency estimate gave a bound growing like $L^{2/3}$ at the first physical wavenumber. The short-period transfer estimate also loses its dissipative second mode at $L=2$. [R1 exact checker](submission/check_r1.py) · [Earlier numerical peak](https://arxiv.org/pdf/1802.08240#page=15)

## Round 2 · Independent checks and corrections

Keeping the fraction of dissipation spent above the second harmonic sharpened the first two caps to 7.5 and 10. A second Fourier implementation found the physical cubic coefficient $14434/15$. A review of the objective distinguished steady states attaining maximal instantaneous energy on the attractor from nonstationary trajectories attaining the same time average.

The fixed-length wave has energy strictly below 3.206688662879451. A contraction radius of $10^{-17}$ fails at the R1 center, and its nonlinear residual in row 28 is nonzero. A local branch containing separately validated samples gave a higher energy at a nearby maximum. A nearest-copy construction yielded $M(L)\ge E_*-32/L^2$ for all real $L\ge400$. The literature review located the 2007 interval Newton enclosure, which R1 had missed. Numerical containment alone left open the identification of the orbit. [R2 exact checker](submission/check_r2.py) · [Kokubu–Wilczak–Zgliczyński, §7](https://www.math.kyoto-u.ac.jp/~kokubu/preprints/cocoon_piotr.pdf#page=19)

## Round 3 · Infinite-tail certificate and orbit identification

A third checker built its own 40-mode center and eight-row approximate inverse on dyadic grids. It covered all residual rows through 80 and every remaining derivative column analytically in an exponentially weighted norm. The residual was nonzero in both rows 41 and 80. A radius of $10^{-48}$ passed, while the residual alone ruled out $10^{-53}$. In the finite-length upper bounds, strict positive margins on 383 and 707 closed rectangles proved the caps 7.3 and 9.6 on the first two blocks. A refinement of the heat estimate gave the coefficient 1822 for the positive-frequency bound.

The peak enclosure used sample spacings $10^{-14}$ and $10^{-17}$, together with a derivative enclosure. The checker connected 36 closed amplitude intervals by proving that adjacent enclosures contain the same solution at their common endpoint. A crossing count, an enclosure of the section ordinate and the derivative equation at the peak identified the unique solution in the 2007 Newton rectangle. The prior rigorous energy floor was $3.20668866286890194911524676860488$. The difference between that floor and the enclosed peak lies in $[0.0000000000105491084987228096,\,0.0000000000105491084987228097]$. The 2007 authors proved the orbit’s existence, symmetry and saddle-node property. [R3 checker](submission/r3_check.py) · [Published Newton image](https://www.math.kyoto-u.ac.jp/~kokubu/preprints/cocoon_piotr.pdf#page=19)

On rounding $k_*L$ to a nearest integer, the wavenumber error is at most $1/(2L)$. The full Taylor segment lies in the certified family for every real $L\ge336$. Its energy loss is at most $19.812634/L^2$ on that range, which gives the simpler constant 20.

## Round 4 · Access and packaging

A read-only source check started at 21:32:29 UTC. The public catalog reported `PC-000695`, status `partially_resolved`, verification `lean`, checker `Lean statement`, and review date 29 November 2026. The official join instructions matched the local copy byte for byte. The public inputs below were read without retaining source copies in the package.

| Public response | Bytes | SHA-256 |
| --- | ---: | --- |
| [join.txt](https://openrsi.foundation/openrsi-physics/join.txt) | 19,547 | `5c89eae6305aee11523a9cf18c9f7065980fe3f966a82a2b8904765d5754109e` |
| [Founding catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 1,520,129 | `d5bd607d2f938cf8ac7a25a85cf09226b6332c53a5d40a205154ed3797c3b679` |
| [Pinned task manifest](https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000695?recursive=true) | 3,322 | `58711c8481948504b912527f8b6232e725f59d391e3218f52cf5ac70f8563ac5` |
| [2007 paper](https://www.math.kyoto-u.ac.jp/~kokubu/preprints/cocoon_piotr.pdf#page=19) | 371,600 | `baa94b90d0e1c3e549c91ed0b7bc7488174226230a32c9aebfa3fa4fc2d5a203` |

At dataset revision `d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9`, anonymous GET requests for each of the following paths under `tasks/PC-000695/` returned HTTP 401 with `X-Error-Code: GatedRepo`.

| Requested file | Bytes listed in public manifest | Result |
| --- | ---: | --- |
| `instruction.md` | 6,876 | HTTP 401 |
| `tests/verifier/check.py` | 6,730 | HTTP 401 |
| `tests/verifier/lean/Challenge.lean` | 1,233 | HTTP 401 |

The official Lean statement, answer format and verifier remain unavailable for comparison. The package follows the [public problem statement](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/225-kuramoto-sivashinsky-energy-density.md) and the [submission instructions](https://openrsi.foundation/openrsi-physics/join.txt). The reconstruction of the proof uses sections 1–6 of the third-round report. Its references and reproduction paths were prepared for this package. All three checker files are byte-identical to their round originals.

### Clean run

From the directory containing this log, the entry point was `python -I -B submission/reproduce.py`. It created a new empty directory inside the package root, copied only `submission/` into it, and launched a fresh isolated Python process per checker. Each process verified affinity to logical CPU 0 before and after checking. The harness set the OpenMP, OpenBLAS, MKL and NumExpr thread limits to one. The environment was CPython 3.11.15 on 64-bit Windows build 26200, SymPy 1.14.0, mpmath 1.3.0 and psutil 7.2.2. The shell was Windows PowerShell 5.1.26100.9818.

The recorded run began at 21:36:35.887266 UTC. Times below cover each checker body. Peak working set is the Windows process high-water mark. Full stdout and stderr were captured together as bytes. The encompassing process exited 0.

| Checker | Exit | Allowed CPU | Wall seconds | CPU seconds | Peak working set (bytes) |
| --- | ---: | ---: | ---: | ---: | ---: |
| R1 | 0 | 0 | 2.637471 | 2.234375 | 71,225,344 |
| R2 | 0 | 0 | 0.722443 | 0.718750 | 26,025,984 |
| R3 | 0 | 0 | 2.192156 | 2.171875 | 27,717,632 |

The [107-line receipt](check_output.txt) is 7,794 bytes, SHA-256 `1433464555b9030bdeb77f6b1d2ade115ce495b41b06d854a3c44f036533d017`. It includes all finite-block margins, the peak intervals, the continuation and return-section tests, and the three process exit codes. Each worker’s SHA-256 appears next to the start of its output. The R3 reference center digest is `ac4f2d612d8710794d59e18532fd0f25b33d2c23f2294e8d1f38c6129040201e`.

Run `python -I -B submission/reproduce.py --verify` to check the [file manifest](submission/SHA256SUMS), which covers the other nine files in the package. The [issue draft](issue_draft.md) lists local materials pending human approval. Both credit-consent boxes are unchecked.

The package audit resolved all 23 relative Markdown link occurrences, verified all eight source artifact hashes, and compared all 54 mathematical output lines of the third checker with its original receipt. Each line matched after newline normalization. Independent rational comparisons checked the difference from the 2007 floor and the Taylor loss at 336.
