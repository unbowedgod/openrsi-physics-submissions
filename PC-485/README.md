# PC-485 · Identifying binary switching defects from resistance measurements

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/559

**Local submission draft for expert review.** Under a finite independent stationary binary Markov model, the joint population law of synchronized resistance vectors at times 0 and one known positive lag determines every visible jump vector, both directed rates and their multiplicities. This allows unknown independent colored Gaussian noise, identical defects and colliding observable levels. Parameters are unique up to permutation and reversal of each defect's state labels.

For exactly two nonparallel jumps, cumulants through four suffice even with arbitrary bias and unequal rates. For at most a known number *m* of symmetric common-rate defects, the sharp order is *2m* when the amplitudes span two channels and *2m + 2* when collinearity is allowed with unknown Gaussian covariance. Two ensembles with identical individual-channel laws and cross-spectra give mixed fourth cumulants of **−58 and −106**. A single multilevel object can also mimic a whole binary ensemble at every time and contact. The microscopic mechanism in a conductor and any shared explanation across materials remain unresolved.

The [proof and source comparisons](submission/proof.md) specify the hypotheses, the all-time lower bounds and a finite-sample limit. The full-law proof separates a Gaussian pair by its moment generating function, then factors a bivariate polynomial built from both endpoints. The fourth-order inverse uses Denis Titov's positive central-gap contrast. His public submission also gives scalar distinct-rate recovery and a minimum-multiplicity criterion. The founding catalog marks PC-485 as partially resolved and assigns expert review. The public index lists no official checker. [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-485) · [Catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [Index](https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/main/problems/index.json) · [Titov #149](https://github.com/OpenRSI-Foundation/physics-commons/issues/149)

## Replay from a clean copy

Copy the complete PC-485 package into its own empty directory, preserving file bytes. Start in that directory with CPython 3.11.15 on x86-64 Windows. Place the new environment beside the package, since the replay checks the exact package inventory. Network access is needed only for installing the three pinned wheels. The verifier runs offline and binds itself to one permitted logical CPU.

```powershell
python -m venv ../pc485-review-env
$reviewPython = '../pc485-review-env/Scripts/python.exe'
& $reviewPython -I -B -m pip --isolated --disable-pip-version-check install --no-cache-dir --no-compile --require-hashes --only-binary=:all: --index-url https://pypi.org/simple -r submission/requirements.txt
if ($LASTEXITCODE -ne 0) { throw 'Dependency installation failed.' }
& $reviewPython -I -B submission/replay.py
if ($LASTEXITCODE -ne 0) { throw 'Package replay failed.' }
```

On glibc x86-64 Linux, the lock file also contains the corresponding psutil wheel hash. The equivalent commands are below. The recorded run used Windows.

```sh
python3.11 -m venv ../pc485-review-env &&
../pc485-review-env/bin/python -I -B -m pip --isolated --disable-pip-version-check install --no-cache-dir --no-compile --require-hashes --only-binary=:all: --index-url https://pypi.org/simple -r submission/requirements.txt &&
../pc485-review-env/bin/python -I -B submission/replay.py
```

The [replay entry point](submission/replay.py) verifies every listed file against [SHA256SUMS](SHA256SUMS), runs the [exact verifier](submission/verify.py) in a fresh isolated interpreter and compares its complete stdout to [check_output.txt](check_output.txt), normalizing CRLF to LF. It exits nonzero on any mismatch. The final fixture line is `PASS | PC-485 exact fixtures | model-conditional partial result | expert review pending`. The receipt is 3,525 bytes with SHA-256 `777ff692469b599a1855aefec651d766077fd7856632e97b7a6304e013df502d`. The mathematical proof covers arbitrary model parameters. The finite exact fixtures check the indicated instances and identities.

The [work log](log.md) records source access, prior-round replay, environment and resource measurements. The [issue text](ISSUE.md) follows the current issue form. The maintainers' review of Denis Titov's #149 points to Picinbono's 1999 paper, Polyspectra of Ordered Signals (DOI 10.1109/18.796366), §III.C, as the source of the Poisson-redraw moment identity behind the central-gap contrast. We did not open that paper. The contrast is used here as stated in #149, and the new content of this package is the one-lag full-law identification with vector jumps and the sharp cumulant orders. Pellegrino, Falci and Paladino (2023, DOI 10.1063/5.0157327) is named in the tracker verification report of #149 as giving the same forward fourth-cumulant law for independent biased binary traps. We did not open it either. [Participation instructions](https://openrsi.foundation/openrsi-physics/join.txt)
