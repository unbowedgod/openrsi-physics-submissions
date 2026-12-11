# PC-432 work log

## Round 1 · Counting and loss of phase

Specified the particle numbers, sea, center-of-mass momentum and polarized internal wavefunction. Pauli blocking gives the source norm. Counting exterior atoms gives the distribution of the number of holes shifted by the number of added constituents. Testing a coarser measurement found free configurations with identical impurity recoil and kinetic energies 22 and 24 in the two examples, respectively, and zero-hole weights 1 and 0 within each example. The free RF detuning is zero. In the interacting model, conjugation supplied same-energy eigenstates with the same complete ejection data. The original single-positive-port Fourier reconstruction used up to seven phase settings per pair for a trimer and nine for a tetramer. The NumPy checker compares reconstructed weights to direct overlaps. [Round 1 program](submission/verify.py)

## Round 2 · Matching and vacuum tests

Reconstructed the contact matrix using fermionic bit-string signs and simulated rotated occupations with Slater minors. Fixed total momentum suggested using all-port parity to isolate one pair. The default matching worked on all 990 no-hole trimer pairs in the eleven-mode test, but admitted unwanted interior configurations on 171 of 7,140 tetramer pairs. Repairing the matching eliminated all such occurrences. Separate fixtures exposed coherent cross-sector contamination and the effect of resolving final energy before rotation. Exact vacuum variances of 242816/1089 and 244976/1089 excluded both trial functions as eigenchannels. [Round 2 program](submission/r2_verify.py)

## Round 3 · Independent exact certificate

Constructed the Hamiltonian from integer determinant minors, isolated the roots of the degree-32 source polynomials using rational brackets and bounded their weights. Rank certificates modulo 1009 established full multiplicity two at every source-visible line in each sector. Tested all 34 forbidden-edge patterns on triples, every completion, and 23,328 oriented grid matchings for one through three exclusive bath modes. Every repaired matching passed. The all-port measurement returned the direct rational channel weight 361/1320 in both mixed-state fixtures. A coherent momentum control produced a spurious parity of one, which ordinary momentum dephasing reduced to zero. [Round 3 program](submission/r3_verify.py) · [Mathematical proof](submission/proof.md)

## Round 4 · Local packaging and reproduction, 2026-12-03 UTC

Read the three prior reports, the Round 1 work log, the three source programs and their receipts. Retained the three programs byte for byte. Adapted the independent derivation into the packaged proof and added the creation operator, spectral-projector details, scope and reviewer commands. The archived source trees are unnecessary for reproduction.

At 21:20 UTC the official submission instructions and public Founding Collection returned HTTP 200. Their SHA-256 hashes were `5c89eae6305aee11523a9cf18c9f7065980fe3f966a82a2b8904765d5754109e` and `d5bd607d2f938cf8ac7a25a85cf09226b6332c53a5d40a205154ed3797c3b679`, respectively. Record 432 gives status `partially_resolved`, type `construction` and verification `expert`. The pinned public index returned HTTP 200 and listed a README as its only tests file. An unauthenticated GET of the task text at that revision returned HTTP 401. Gated wording and package-specific rules remain unverified. [Instructions](https://openrsi.foundation/openrsi-physics/join.txt) · [Catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [Pinned index](https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000432/?recursive=true) · [Pinned task request](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/resolve/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000432/environment/task/task.md)

### Packaged run

From the folder containing the README, the measured command was

~~~sh
python -I -B submission/run_checks.py
~~~

The run began at 21:21:33 UTC and ended at 21:21:59 UTC. It used CPython 3.11.15 on Windows AMD64, NumPy 2.4.6 and psutil 7.2.2. The wrapper ran each checker in its own process on logical CPU 0 with assertions enabled. The NumPy wheel reported OpenBLAS 0.3.31.188.0. Worker timings cover the checker call and peak working sets cover the worker process, including its interpreter. Each returned exit code 0. The wrapper wrote all checker stdout, normalized to LF, to the combined receipt through the capture command below. Resource diagnostics were on stderr. [Full stdout](check_output.txt) · [Runner](submission/run_checks.py)

| Checker | Time (s) | Peak working set (MiB) | SHA-256 of checker stdout, LF |
|---|---:|---:|---|
| Round 1 | 0.787 | 39.49 | `d7b2413d161b6c1a41e71238313a4048a9e2719f80ddfb5c323937240f8bb545` |
| Round 2 | 1.287 | 41.99 | `d27cbd99a69d0bceace1880c522111550a6a97552fc65b5085f9f9c503e4b906` |
| Round 3 | 22.744 | 27.65 | `40434c43cadee3eceb7037f6406db010d6faa846808686599311d8b282ba076a` |

The combined receipt is 7,331 bytes, SHA-256 `92c30cc1cb8f6237acac60f9d33465aec419a06115efcae17662d49aefb43449`. The Round 1 and Round 3 streams matched their earlier receipts. The Round 2 stream matched the complete checker-stdout section of its prior receipt, which also contained historical wrapper metadata. The packaged command can be captured with the following equivalent Python invocation. The filename is relative to the package root.

~~~sh
python -I -B -c "from pathlib import Path; import subprocess,sys; result=subprocess.check_output([sys.executable,'-I','-B','submission/run_checks.py']); Path('check_output.txt').write_bytes(result)"
~~~

The SHA-256 fingerprint of the ten pre-existing PC-432 files was `d5211cf25bf4c2dbe7d83adeef6b55fd16609ce81c3e80e681a04626a601c908`, computed over filename-sorted ASCII lines with lowercase SHA-256, two spaces, basename and LF. The package manifest uses relative paths and covers every distributed file except the manifest itself. [Package hashes](submission/SHA256SUMS)

A second packaged run, using the byte-comparison command in the README, returned exit code 0 and printed `receipt matches`. It reproduced all 7,331 bytes. With each worker again bound to CPU 0, the respective time/peak working-set pairs were 0.471 s / 39.56 MiB, 1.052 s / 41.92 MiB and 11.705 s / 27.89 MiB. A separate inventory audit checked all ten original files against their pre-packaging fingerprint, compared all three packaged scripts byte for byte with their originals, checked all 23 relative Markdown links, and verified the issue fields, contributor line and two unchecked consent boxes.

The issue remains a local draft. Public materials and credit consent await human approval. The numerical witness concerns the specified finite Hamiltonian. Physical 3D bound residues, experimental realization and expert adjudication remain open.
