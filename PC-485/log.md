# PC-485 work log · 3 December 2026

## Source and submission requirements

Opened the official problem page, founding record PC-000485, repository index and current join.txt. The catalog marks the origin of near-inverse-frequency resistance noise in solids as partially resolved, with expert verification. The index has `verification: V6` and `has_checker: false`. The local submission follows the expert route. The human approval step, public materials URL and both credit-consent decisions remain pending. [Official page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-485) · [Catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) · [Index](https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/main/problems/index.json) · [Instructions](https://openrsi.foundation/openrsi-physics/join.txt)

A public issue search for the quoted PC-485 identifier in the Commons repository returned one issue. Read Denis Titov's issue, including the existing review labels, and his derivation at commit `1d84e56e9855bd0f0316750bf0c680f184c37f6f`. His scalar contrast, rate reconstruction and fourth-order compatibility analysis are attributed in the proof and draft. Read the mathematical and physical sources linked in the proof. For Pulford, Kennedy and Chung, consulted their article through the indexed full text of the ANU author copy and checked the DOI. For Yakowitz and Spragins, consulted the authors' abstract and checked the DOI. The public web reader opened the two APS abstracts where a plain scripted request returned HTTP 403. A direct HTTP GET opened the official guide where the web reader failed. [Titov's issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/149) · [Pinned derivation](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/1d84e56e9855bd0f0316750bf0c680f184c37f6f/pc-485/README.md)

| Public input fetched directly | SHA-256 of response bytes |
|---|---|
| Official join.txt | `5c89eae6305aee11523a9cf18c9f7065980fe3f966a82a2b8904765d5754109e` |
| Founding catalog | `d5bd607d2f938cf8ac7a25a85cf09226b6332c53a5d40a205154ed3797c3b679` |
| Repository index | `fc26d80e4aaa37289b470a9b9296f8c4689ac589961554148cdb0e58c1e12626` |
| Titov's pinned mathematical note | `d7aea9271d0305cc6d4e03970495b98852e79dcde216c44b657d08aa9ceb3eaa` |

## Prior-round evidence

Read the R1 derivation, R2 adversarial analysis and R3 mathematical report. R1 developed the two-endpoint factorization and the sharp symmetric common-rate thresholds. A scalar spectrum and separate channel histograms were insufficient to match the sources across contacts. R2 tested incommensurate jumps and degenerate cumulants, added the common-offset compatibility check, and extended the biased two-contact inverse to unequal rates using one lag. R3 checked a finite-support encoding, a singular Gaussian fixture, the Hessian inverse, a multilevel mimic and finite-record limits. A single numerical covariance experiment in R2 used 90-digit arithmetic and fixture-specific rationalization. The packaged Gaussian fixture is exact.

Reran `python -I -B r3_verify.py` from the existing R3 input directory. Its driver replayed R1 and R2, compared both earlier receipts byte for byte, then exercised the R3 fixtures. After CRLF-to-LF normalization its own full stdout also matched the existing receipt. SHA-256 values of the ten local source files agreed before and after this replay.

| Historical receipt | Bytes | SHA-256 |
|---|---:|---|
| R1 | 2,972 | `f2766d2a5eeb957280213330e911fd7361e149ea7b8c6b4834287accf0b19f4f` |
| R2 | 6,956 | `4d01d8ae87fab85b241d84786ec5d544746a9e52fcb121f8b8d10420b143f7d4` |
| R3 | 3,717 | `a20aacfa85905670f9218c71501a7eb79d3e80e5aab3d23a78859bc3be911cba` |

## Package and exact replay

Wrote a standalone proof and adapted the exact R3 fixtures into one executable. Removed the historical file dependencies, added direct rate round trips at $h=7/3$, and asserted the expected collision count and held-out prediction. The original R3 verifier's SHA-256 is `173d14903afb159cb91dabb465e977d535335e33bbebdf9944497b8e813f6433`. The general real-coordinate, arbitrary-count and all-time assertions rely on the proof.

Created a clean package copy and a fresh Windows x86-64 CPython 3.11.15 virtual environment without inherited site packages. Installed the three pinned wheels with pip hash verification, disabled its cache and ran the isolated verifier. The first clean fixture run exited 0 with empty stderr and a single-CPU affinity restriction. The verifier ran for 13.328 seconds. Polling the verifier process tree approximately every 20 ms gave a maximum observed resident working set of 81,498,112 bytes, including the Windows virtual-environment launcher. This is a sampled working-set measurement for the verifier run, excluding environment setup. Commands for reproducing the final package and checking its output and inventory are in the [README](README.md).

| Fixture result | Observed |
|---|---|
| Full-law collision | 4,096 latent pairs, 484 observed pairs, six recovered factors including an identical pair |
| Singular Gaussian recovery | Marginal rank 2, pair rank 3, nonsymmetric lag block, 36 joint atoms |
| Exactly two nonparallel defects | $p=1/2$ and $p=(3+\sqrt3)/6$, persistences $1/4$ and $3/5$, held-out contrast $360559/4096$ |
| Individual scalar laws and spectral matrix agree | Mixed fourth cumulants −58 and −106 |
| Symmetric-class lower bounds | Planar gaps through cap 10, collinear root brackets through cap 7 |
| Multilevel mimic | Exact $16\times5$ generator intertwining for four identical bits |
| Finite-sample obstruction | At 10,000 independent pairs the optimal equal-prior error exceeds $19999/40000$ |

The [recorded full stdout](check_output.txt) has 3,525 LF-normalized bytes. SHA-256 is `777ff692469b599a1855aefec651d766077fd7856632e97b7a6304e013df502d`. The [manifest](SHA256SUMS) covers every deliverable except itself. The working package contains authored text, verification source, dependency pins, hashes and local output. All public access was read-only.

A separate full-package replay from a fresh directory and virtual environment verified all eight manifest entries and all 3,525 receipt bytes. The wrapper and verifier together ran for 11.823 seconds with empty stderr and exit code 0. The maximum sampled resident working set for the full process tree was 101,617,664 bytes. Changing one byte sequence in a disposable copy of the README caused the replay to reject its SHA-256 before running the fixtures. The external links in the package resolve to 18 distinct references checked during source review. Internal links and the issue fields, contributor line and two empty consent boxes were also checked.
