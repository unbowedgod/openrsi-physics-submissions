# PC-705 work log

Round 4 is a local pre-approval package for Danilo Hernandez’s independent corroboration of Kaiwen Jin’s earlier strict-interval claim. The work took place on December 3, 2026 in New York. The clean replay began on December 4 at 00:08:14 UTC.

## What the preceding rounds established

- **Round 1.** Constant speed caps on the symmetric chart give gain $A-1/2$. One continuous update improves this to $A-13/24$. They lose strictness at $3/2$ and $37/24$ respectively. A direct state-mesh implementation of Jin’s directional comparisons, with iterative positive-cap tightening, then certified the entire depth range at $A=15707/10000$ in 444 leaves. The outer calculation excluded $1/50\le y\le7/10$ in 187 leaves at $A=3927/2500>\pi/2$. The common-speed proof for zero curvature applies throughout the strict interval. The separate 444-leaf run is historical evidence. Round 4 replays the 187-leaf proof used for the strict-interval conclusion.
- **Round 2.** A finer uniform mesh by itself lost the strict margin near zero. At $A=15707/10000$ a 4,096-cell test was inconclusive on three isolated depths. A 16,384-cell test excluded each. This motivated a uniform small-depth estimate and a separate computation on $[1/100,1/50]$. The local 4,111-cell dyadic checker reproduced the perturbative proof with a bound strictly below $-3y^2/20$. A 200-box starting partition and four bisections gave 204 middle leaves. The author’s frozen checker was also run separately.
- **Round 3.** A second local implementation used 4,096 graded cells, a fixed-point defect estimate and an algebraic inverse-square-root remainder. The separate proof review treated a potentially nonmonotone driving feedback, zero velocities at a cap, the moving integration limit and the loss from taking a suffix infimum. Seven analytic implications were formalized in Lean. The whole delay theorem and the computation-to-convergence argument remained mathematical work. [Packaged argument](submission/proof.md)

## Sources and priority

The public catalog statement, the instructions’ solution-issue fields, the frozen AIM target, Jin’s original PR and its frozen solution tree were opened directly. The catalog lists `PC-000705`, checked 2026-11-29, with status `partially_resolved` and verification `lean`. The pinned AIM statement includes all histories, both signs of curvature, the allowed single extremum, and only the strict linear slope interval. [Catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [Instructions](https://openrsi.foundation/openrsi-physics/join.txt) · [Pinned AIM statement](https://raw.githubusercontent.com/MColbrook/AIM/b2ec0fac559f532fc0ed04fce81deea0ce07c68b/problems/322-generalized-wright-global-attraction.md)

The PR was created at 15:49:03 UTC on 2026-12-03 and still showed open and unmerged at inspection, with zero submitted reviews, zero issue comments and zero inline review comments. The PR is a proposed resolution. It predates the local calculations and claims exactly the full strict interval for the permitted turning-point class. Exact read-only searches of the Commons tracker for `PC-705` and `PC-000705` returned zero items at inspection. [Jin’s PR](https://github.com/MColbrook/AIM/pull/218) · [PR metadata](https://api.github.com/repos/MColbrook/AIM/pulls/218) · [Reviews](https://api.github.com/repos/MColbrook/AIM/pulls/218/reviews) · [Inline comments](https://api.github.com/repos/MColbrook/AIM/pulls/218/comments) · [Issue comments](https://api.github.com/repos/MColbrook/AIM/issues/218/comments)

The manuscripts of Liz et al. and Díaz et al. were opened to check the published $3/2$ bound for the decreasing-or-unimodal class and the $37/24$ bound for decreasing feedback. The review’s strict-interval comparison builds on Jin’s later four-velocity and near-zero construction. [Liz et al.](https://www.dma.uvigo.es/~eliz/pdf/lprtt.pdf) · [Díaz et al.](https://arxiv.org/html/2502.15965) · [Jin’s manuscript](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/paper/manuscript.tex)

| Opened source bytes | SHA-256 |
|---|---|
| Official `join.txt` | `5c89eae6305aee11523a9cf18c9f7065980fe3f966a82a2b8904765d5754109e` |
| Official catalog, entire response | `d5bd607d2f938cf8ac7a25a85cf09226b6332c53a5d40a205154ed3797c3b679` |
| Catalog statement field, UTF-8 | `49307b413bcb6002bace40dede15b6c714c355bdfa546528eedf32741b522ca6` |
| Pinned AIM target | `097c3b1b66e60325f12fde13d0a46e8bea1271f398c86c080646b8569c3e8669` |
| Jin’s manuscript, TeX | `ad29b8011e492588402fc9d028265e210c255eb11de610b1f4f5e93d015d11e5` |
| Jin’s top-level verifier | `75ce05741e0a1e39fada4c397a1a1c6c9df30efcd49cfe5ce01d04c37eb93285` |
| Jin’s reference output | `36ad141897f8aa96cf38a5b504dabac5bad1e2ba2f37a87a44cb3139c97aa30a` |
| Jin’s 13-entry manifest | `a9d835a71a7aae0385f76b402cf51620c6f5c57ac9ef250075912e41a7dc88a2` |
| Pinned public Hugging Face task tree | `5f341320b12b066dae3842ace91e40b9e3e0bf9d6f980831cda46c004460d77e` |

At the PR head, the complete, untruncated Git tree showed no applicable license file under the solution or at its ancestors. A license file in an unrelated Lean project concerns a different directory. The root and solution READMEs and frozen source files supplied no explicit redistribution grant for these materials. All thirteen file digests were checked against the upstream list. The package ships local code, derived arithmetic records and bibliographic references. Author files are retrieved from commit `e4aec6e0a078b2211ce7d2594467c0128870aa30` in memory during replay. [Tree at the PR head](https://api.github.com/repos/yuiyuiui/AIM/git/trees/e4aec6e0a078b2211ce7d2594467c0128870aa30?recursive=1) · [Jin’s README](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/README.md) · [Manifest](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/SHA256SUMS.txt)

## Fresh package replay

The seven inherited local source files were copied byte-for-byte. Round 4 added a driver to expose every accepted band as a CSV record, a metadata-only source/access probe and a clean-replay driver. `band_records.py` calls the Round 2 middle trial and the Round 1 outer exclusion kernel. It checks the two complete partitions and the earlier exact minima. Its first run generated the two CSVs. A second execution regenerated their bytes from scratch in the empty replay directory and compared them to the shipped copies.

From the package root the executed proof commands were as follows. `PC705_MATHLIB` and `PC705_LEAN` identified the existing, pinned local toolchain described in the README. The outer command’s binary stdout and stderr were directed into `check_output.txt`. Each child command, full output, return code and elapsed time are included there.

~~~powershell
py -3.13 -B -X utf8 -u submission/band_records.py --write-new
py -3.13 -B -u -X utf8 submission/replay.py
~~~

The clean stage copied twelve computational inputs, cleared `PYTHONPATH`, disabled bytecode writes, set common numerical thread limits to one and restricted the process affinity to logical CPU 6. Windows reported affinity mask 64 on the replay worker, state-mesh child and Lean child. An existing prebuilt mathlib at `0df444a360eaa60ab8c11dca51a86af692955474` had a clean tracked tree. The toolchain was Lean 4.33.1, commit `819816b2e0a3bf405af45ae5c7af2491d8f5bee6`. The interpreter was Python 3.13.3 AMD64 with NumPy 2.4.4. [Driver](submission/replay.py) · [Complete output](check_output.txt)

| Local check | Observed result |
|---|---|
| Round 1 Fraction audit | Four charts, 400 radial cells. |
| Round 2 edge checks | 136 exact-chart cells with cell contact, partial last cell and plateau. Eight strict-cost boundary probes passed. A deliberately overflowing 47-cell chart hit its guard. |
| Uniform small-depth checker | For positive and negative gains respectively, the upper coefficients after division by $y^2$ were $-8672874714699/54975581388800$ and $-4585522145591/27487790694400$. |
| Graded small-depth checker | The corresponding upper coefficients were $-282673972357574093/1801439850948198400$ and $-149381471733837993/900719925474099200$. Both are below $-3/20$. |
| Middle state mesh | 208 tests, 204 leaves. Minimum positive gap $173775317983/288230376151711744$. Minimum negative gap $3405976406031/36244969801077751808$. Both occur on $[1/99,4/395]$. |
| Outer state mesh | 373 tests, 187 leaves. Minimum final gap $144879597101/288230376151711744$ on $[15/512,1517/51200]$. |
| Local Lean sublemmas | `shiftedCost`, `dilationCost`, `positiveDriver`, `transportedGain`, `movingEndpoint`, `suffixLoss` and `leftCost` in namespace `PC705` each printed `[propext, Classical.choice, Quot.sound]`. |

The middle and outer CSVs contain 19,132 and 11,979 bytes respectively. SHA-256 with the header is `61f243930c5e63a322858e9dbd52c4f0fa4ed2b9c7277e33d9d3702e660a0939` and `cfa5cae661e26d0cda1a8d9fd59f8b3d4da70f9de3a28729581747ed7a5ad9e7`. An additional exact-fraction read-back checked the 204 and 187 increasing, contiguous positive-width rows, positive gaps and total lengths $1/100$ and $17/25$. [Middle records](submission/middle.csv) · [Outer records](submission/outer.csv)

The fresh public task tree returned HTTP 200. Ten anonymous GETs to pinned official task, statement, toolchain and verifier files returned `401 GatedRepo`. The two copies of `Challenge.lean` are Git blob `39d17f1743401b2cdbcc1f12bfbbd67bd20888ab`. The official checker is listed as blob `5c10d2b5699046ae835d7bfebcd0f38007c70276`. This package has no official checker run, whole-theorem Lean acceptance, milestone or score. [Official public tree](https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000705?recursive=true) · [Access probe](submission/source_access.py)

## Jin’s separate verifier run

The loader authenticated all thirteen files from the pinned upstream manifest. Its six observed records matched Jin’s reference exactly after removing the per-band wall-time field. His inner calculation uses 4,096 uniform cells and 26 fixed-point iterations. His five outer bands use feedback-level meshes and tested 1,441 boxes in all, of which 723 were leaves. The following are Jin’s verifier’s results in the fresh run. The CSVs in this package are the two local state-mesh covers reported above. [Upstream verifier](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/code/verify_aim322_certificate.py) · [Upstream reference output](https://raw.githubusercontent.com/yuiyuiui/AIM/e4aec6e0a078b2211ce7d2594467c0128870aa30/research/solutions/322-generalized-wright-global-attraction/code/reproduction.json)

| Jin depth band | Tested | Leaves | Smallest certified gap |
|---|---:|---:|---|
| $[1/100,3/200]$ | 709 | 355 | $95517380923800864631/18889465931478580854784000000$ |
| $[3/200,1/50]$ | 231 | 116 | $3831761989152175/151115727451828646838272$ |
| $[1/50,1/25]$ | 323 | 162 | $170609379708736501/1208925819614629174706176$ |
| $[1/25,3/50]$ | 63 | 32 | $588970847618933291/1208925819614629174706176$ |
| $[3/50,7/10]$ | 115 | 58 | $723888927898763727/604462909807314587353088$ |

The author-verifier process reported 560.545 seconds wall time inside the replay, 557.500 seconds CPU time and 59,420,672 bytes peak working set. The parent measured 562.934 seconds including retrieval and startup. The complete clean package replay exited 0 in 863.321 seconds. Its final lines were

~~~text
PASS part=all matching_records=6 wall_s=560.545 cpu_s=557.500 peak_working_set_bytes=59420672
exit=0 elapsed_s=562.934
PASS requested section all
PASS clean replay part=all inputs_unchanged=12 elapsed_s=863.321
~~~

## Package read-back

The 12,713-byte raw transcript has SHA-256 `50811ea7effb6aa78447e9b68d52590451ccf9e35c06ba8ac6358957caf45d22`. The seven archived source copies matched their originals. All sixteen original Round 1–3 names and byte hashes matched the inventory taken before packaging. The SHA-256 of that inventory, sorted by filename and encoded as ASCII lines `digest  filename` with LF terminators, is `abf94b332ce25545c572a13534367325c36a859ce44f99a76d90ab81b46a36a0`. The built mathlib checkout and all eight dependency checkouts named by its manifest matched their pinned Git revisions and had clean tracked sources.

Each of the twenty distinct public reference links in the documents returned HTTP 200 on read-back. The ten separate probes of gated task files are recorded in the transcript. Package validation checks the relative document links, all seventeen manifest entries, the exact contributor line, two unchecked consent boxes and the absence of private paths or credentials. The anonymous access probe preserves only status and public blob identifiers. The local issue draft and a public materials URL await human approval. [Transcript](check_output.txt) · [Manifest](SHA256SUMS) · [Issue draft](issue_draft.md)
