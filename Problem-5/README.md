# Problem 5 Solution: Ancilla-Free 2D Spinful Fermi–Hubbard Encodings (`2,108` on 8×8, `10,112` on 16×16)

**Problem:** [Problem 5 (`hubbard-encoding-cost`) — Hubbard model encoding: minimum total Pauli weight without ancillas](https://openrsi.foundation/openrsi-physics/#task-hubbard-encoding-cost)

## Main Result

We construct explicit, verified, ancilla-free Majorana-to-Pauli encodings for the open 2D spinful Fermi–Hubbard Hamiltonian on $8 \times 8$ (128 qubits, 640 nonconstant Pauli terms) and $16 \times 16$ (512 qubits, 2,688 nonconstant Pauli terms) square lattices:

| Lattice | Qubits (0 ancillas) | Nonconstant Terms | **This Submission** | Builder SA Baseline | Published Mean (`arXiv:2604.17630v2`, Table S3) | Reduction vs. Builder / Published |
|---|---:|---:|---:|---:|---:|---|
| **8×8** | 128 | 640 | **2,108** | 2,127 | 2,534.4 ± 71.1 | **−19 (−0.89%)** / **−426.4 (−16.82%)** |
| **16×16** | 512 | 2,688 | **10,112** | 10,336 | 13,254.3 ± 55.4 | **−224 (−2.17%)** / **−3,142.3 (−23.71%)** |

### Term-Class Weight Breakdown

| Lattice | Hopping (count / weight) | Number (count / weight) | Onsite Quartic (count / weight) | Total Weight |
|---|---:|---:|---:|---:|
| **8×8** | 448 / 1,678 | 128 / 215 | 64 / 215 | **2,108** |
| **16×16** | 1,920 / 8,172 | 512 / 970 | 256 / 970 | **10,112** |

## Repository Contents

- `submission/L8.txt` — Verified 256-line Majorana Pauli table on 128 qubits (total weight **2,108**).
- `submission/L16.txt` — Verified 1,024-line Majorana Pauli table on 512 qubits (total weight **10,112**).
- `submission/verify_encoding.py` — Independent Python 3 verifier checking exact pairwise anticommutation across all $\binom{2M}{2}$ Majorana pairs (`32,640` for $L=8$, `523,776` for $L=16$), exact qubit width (0 ancillas), and exact total Pauli weight across all 640 and 2,688 distinct nonconstant terms.
- `check_output.txt` — Recorded independent verification transcript.
- `log.md` — Two-round optimization and verification log.

## Reproduction

```bash
python3 submission/verify_encoding.py 8 --table submission/L8.txt
python3 submission/verify_encoding.py 16 --table submission/L16.txt
```

## Sources Opened and Verified

- OpenRSI-Physics Problem 5 specification (`hubbard-encoding-cost`): https://openrsi.foundation/openrsi-physics/#task-hubbard-encoding-cost
- Yang, Wu, Yang, Wu, and Liu, *arXiv:2604.17630v2* (October 2026), Sections II.1, III.2, Eq. 7, Eq. 20, and Table S3: https://arxiv.org/html/2604.17630v2
- OpenPhysics-Bench setup review for `hubbard-encoding-cost`: https://github.com/OpenRSI-Foundation/openphysics-bench/tree/main/reviews/hubbard-encoding-cost
