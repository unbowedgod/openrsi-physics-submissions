# PC-657 work log

All four rounds took place on 3 December 2026. The package follows the solution-issue template and retains a local draft for human approval. The two consent boxes are unchecked. [Official instructions](https://openrsi.foundation/openrsi-physics/join.txt) · [Issue draft](issue_draft.md)

## Development history

| Round | Work and outcome |
|---|---|
| 1 | Enumerated two-column transfer ratios and plaquette transport. A position-dependent comparison with a free-end optimal coupling gave contraction for a fully surrounded block of length $2^{29}$. A stationary update coupling yielded weak spatial mixing. A search using sums of one-site marginal differences fell short of the required $2\times6$ one-step threshold. |
| 2 | Checked the cut-and-tail disintegration and finite-volume drift. Summing the end correction by distance reduced the block length to $2^{25}$. Conditioning on a common proper hole coloring gave restricted defect-distance decay. Adding two disjoint pair terms to the observable produced the $2\times6$ witness. Direct depth-first enumeration computed the sixteen integer rows. |
| 3 | Counted transfer entries by bitset intersection, tested the conditional laws on 512 clipped masks/pin fixtures, and solved the 989 plaquette transports independently with primal and dual certificates. Parity enumeration of the explicit patch reproduced all sixteen depth-first rows. Reweighting by a common acceptance function extended the bounded-hole estimate to equal adjacent pins under the crossing-edge convention. Two Lean kernels accepted the ten arithmetic declarations. |
| 4 | Reopened the public sources, read the three earlier reports and archived transcripts, verified all entries in the three earlier manifests (27, 10 and 13 entries), and copied the six core files byte for byte. Prepared the proof with the entire patch, observable and row table. Replayed the package directly and reran a clean six-file copy. |

The remaining geometric difficulty is an unchanged exterior vertex near the target while the single changed vertex recedes. Fully surrounded updates omit that shallow vertex from the guaranteed interior loss. Bounding the missing-site count gives a clear annulus for the conditional argument. Unrestricted regions can have arbitrarily many missing sites there. [Proof, §§3–4](submission/proof.md)

## Source checks

Round 4 opened the current submission instructions and selected catalog entry. The catalog identifies PC-000657 as open with Lean verification. The live issue search for “PC-657” returned only #100. In that issue Denis Titov credited Platnick and Randall and distinguished the free-boundary rectangle result from the single-defect problem. The reply was an automated intake acknowledgment. [Catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [Issue #100](https://github.com/OpenRSI-Foundation/physics-commons/issues/100)

The public tree for revision `d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9` returned HTTP 200. An unauthenticated read of each path below returned HTTP 401. The official checker verdict and formal statement comparison are unavailable. The package only relies on the public catalog for the challenge statement. [Pinned task tree](https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000657?recursive=true)

```text
401  environment/task/task.md
401  environment/task/files/lean/Challenge.lean
401  tests/verifier/lean/Challenge.lean
401  tests/verifier/statement.md
401  tests/verifier/check.py
```

Historical context comes from the six-color literature, Peled and Spinka’s account of the five-color problem, and Weitz’s influence criteria. The imported estimate is specifically Lemma 3.1, with both physical ends free, a proper or absent opposite wall, and the paper’s directional seam conditions. Section 2 of the packaged proof accounts for the changes required to restore the two pinned ends. [Achlioptas et al.](https://arxiv.org/pdf/cond-mat/0508737) · [Goldberg et al.](https://arxiv.org/pdf/math-ph/0507067) · [Peled–Spinka](https://arxiv.org/html/2001.11566v2) · [Weitz](https://www.ias.edu/sites/default/files/math/csdm/04-05/dweitz_combinatorial_criteria_for_uniqueness.pdf) · [Platnick–Randall](https://arxiv.org/html/2611.35288v1#S3.SS1)

## Platnick–Randall ancillary replay

The development rounds rebuilt the authors’ tables. For Round 4 the archived Round 3 transcript and source hashes were checked against the published v1 sources. The ancillary bounds below come from that earlier run. The new Round 4 executions covered the separate six-file Python/Lean core. The preprint’s enclosure and induction are mathematical inputs to the use of its finite certificate. [Appendix A](https://arxiv.org/html/2611.35288v1) · [Authors’ verification guide](https://arxiv.org/src/2611.35288v1/anc/README.txt) · [Source manifest](https://arxiv.org/src/2611.35288v1/anc/SHA256SUMS)

| Certificate | Coverage | Maximum, in millionths |
|---|---:|---:|
| Two-wall half table, depth 5 | 13,846 prefixes, deficit 0 at epoch 11 | 1,587,253 |
| One-wall half table, depth 4 | 5 prefixes, deficit 0 at epoch 11 | 1,358,039 |
| Central representative 0 | 12,645 canonical roots | 999,965 |
| Central representative 2 | 37,485 canonical roots | 999,962 |
| Central representative 5 | 101 canonical roots | 934,373 |

The central cutoff was 999,970 millionths. Round 3 used clang++ 23.1.7 (LLVM commit `6532c21545b74e8dbc62183785d397da73e2442e`), one logical CPU, assertions enabled, C++17, `-O3 -ftrapv` and `-Wl,--threads=1`. Each of the two large central classes ran with stride 16 and every offset in sequence. The third used stride 1. The following commands describe its build and complete set of checks in portable shell notation. The authors also provide an unsharded script that covers all three classes. [Authors’ check.sh](https://arxiv.org/src/2611.35288v1/anc/check.sh) · [Half-strip code](https://arxiv.org/src/2611.35288v1/anc/half_strip.cpp) · [Center code](https://arxiv.org/src/2611.35288v1/anc/center.cpp) · [Transfer header](https://arxiv.org/src/2611.35288v1/anc/transfer.hpp)

```sh
clang++ -std=c++17 -O3 -ftrapv half_strip.cpp -o half_strip
clang++ -std=c++17 -O3 -ftrapv center.cpp -o center
./half_strip 5 0 two.bin
./half_strip 4 1 one.bin
for b in 0 2; do
  for i in 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15; do
    ./center "$b" two.bin "$i" 16 || exit 1
  done
done
./center 5 one.bin 0 1
```

| Item | SHA-256 |
|---|---|
| Source manifest | `a540575e42fa029b56533411b047e8840d5d3a92360469f1cb85b728313c6c27` |
| transfer.hpp | `9d9d5a8dbece7d3323fe2d400a1d0f71f3ef80b83a5e7417ffd2c9d0c9a1dbff` |
| half_strip.cpp | `9c5dc6ef6e67418214d72bcd2fe8a3d0c515814d15d6bd40806ea9aeac8cc97d` |
| center.cpp | `f8f1da91f39c2fcca9308d6442189ee5388ffb273838805e4633ffab8caa98c4` |
| two.bin, rebuilt | `a83bc109d71bbdf71c8e41e63d6674a294999a9b924ffc430d87d08c7ac78c08` |
| one.bin, rebuilt | `111a3190cf37a86ada8a28191103aec4a31925ff22a91c52694518f4e8c89ae6` |
| Round 3 ancillary transcript | `d411d211d04c705a8a4cdb91795852903b789c0d1980c8100f963a8f718de96c` |

## Package replay

The first Windows affinity probe used an incorrectly sized pseudo-handle and stopped before launching the computation. Supplying a pointer-sized handle verified the child mask as `0x1`. The packaged directory then ran in 111.766 seconds and a copy containing exactly the six core source files ran in 50.625 seconds. Each replay used `python -I -B -X utf8`, four serial standard-library programs, and both Lean toolchains with `-j1`. Both produced SHA-256 `feab890ee098323bbb7561798ed6cb8b205791849959e2d282999be2e94039b7` for the same exact JSON. The elapsed time is machine-dependent. [Executable reproduction instructions](README.md) · [Full local checker output and package hashes](check_output.txt)

The Round 4 source-tree audit covered 137 pre-existing files. The before/after inventory digest was `08ebd7cf3f27d0baf15bad5977bd218755886afea1948477c23f2f1a2f93cda2`, over UTF-8 lines of the form `sha256  relative/path` with LF endings and paths sorted lexicographically. All earlier reports, source inputs, computational receipts and local builds were preserved.
