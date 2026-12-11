# PC-432 · Measuring a dressed impurity channel in finite volume

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/555

**Partial result.** In a box with fixed bath number, counting all atoms outside a specified sea gives its zero-hole weight. At fixed total momentum, two phase settings per determinant pair recover a complex coherence. For one specified trimer or tetramer reference, one phase setting per contributing pair and one shared occupation measurement suffice. The proof gives the matching rule for up to three exclusive bath modes, the extension to momentum-diagonal ensembles, and a counterexample for coherent momentum mixtures. [Proof](submission/proof.md)

In two interacting eleven-mode examples the selected eigenspaces have dimension exactly two. Conjugate members have identical momentum- and energy-resolved ejection probabilities. For the same polarized reference one member has weight in [0.31444829283, 0.31444829284] or [0.40584231731, 0.40584231732], respectively. Its partner has weight exactly zero. Both trial references fail their vacuum eigenfunction tests. Physical 3D bound residues and an experimental implementation remain open. [Exact certificate](submission/r3_verify.py) · [Full local output](check_output.txt)

## Reproduce

Run from the folder containing this README. The independent exact certificate uses only the Python standard library, with assertions enabled. All fixture data and Hamiltonian entries are generated from the definitions in the package.

~~~sh
python -I -B submission/r3_verify.py
~~~

For all three checkers, use a Windows or Linux Python environment with NumPy and psutil installed. The recorded environment was 64-bit CPython 3.11.15 on Windows AMD64, NumPy 2.4.6 with OpenBLAS 0.3.31.188.0, and psutil 7.2.2. In a fresh environment the dependency installation command is

~~~sh
python -m pip install numpy==2.4.6 psutil==7.2.2
~~~

The following commands verify the file inventory and run all three checks offline. The launcher pins itself and its sequential workers to one logical CPU. The two NumPy programs also set their numerical thread limits to one before importing NumPy.

~~~sh
python -I -B submission/run_checks.py --verify-files
python -I -B submission/run_checks.py
~~~

Standard output contains the full checker outputs, exit codes, and SHA-256 hashes of each program and its LF-normalized output. Resource measurements go to standard error and are recorded in the log. To compare a rerun byte for byte with the packaged receipt on the recorded platform, run

~~~sh
python -I -B -c "from pathlib import Path; import subprocess,sys; data=subprocess.check_output([sys.executable,'-I','-B','submission/run_checks.py']); assert data==Path('check_output.txt').read_bytes(); print('receipt matches')"
~~~

Across platforms, the environment header and last digits of the two NumPy reports can vary. The exact program uses integers, rational intervals, modular elimination and formal phase exponents. Its transcript ends with `PASS | PC-432 Round 3 local exact certificate`. [SHA-256 manifest](submission/SHA256SUMS) · [Run history and resources](log.md) · [Issue text](ISSUE.md)

## Sources and review status

Lan and Lobo motivate the 3D reference states. Qu et al. describe the related 2D molecular entrance. The proof credits earlier RF, parity, orbital tomography and momentum-control work where it is used. [Lan and Lobo](https://arxiv.org/html/1404.3220v1) · [Qu et al.](https://arxiv.org/html/2209.10998) · [Proof and precedents](submission/proof.md)

The public Founding Collection assigns PC-432 to **expert review**. At revision `d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9`, the public index lists only a README under tests. An unauthenticated request for the pinned task text returned HTTP 401. Package-specific instructions remain unverified. The passes here are local and carry no official verdict or score. [Catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [Pinned task index](https://huggingface.co/api/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000432/?recursive=true) · [Submission instructions](https://openrsi.foundation/openrsi-physics/join.txt)
