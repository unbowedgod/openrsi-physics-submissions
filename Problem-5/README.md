# Problem 5 | Site-major Hubbard encodings

| Open lattice | Qubits | Ancillas | Distinct Hamiltonian terms | Total Pauli weight |
|---|---:|---:|---:|---:|
| 8 x 8 | 128 | 0 | 640 | 2,108 |
| 16 x 16 | 512 | 0 | 2,688 | 10,096 |

For site `i = y*L+x`, rows `4*i` through `4*i+3` (zero based) give the two Majoranas for spin 0 followed by the two for spin 1. Columns index qubits. The verifier checks each pair for anticommutation, constructs the number, on-site interaction and nearest-neighbor hopping terms, and sums the weights of their distinct nonidentity Pauli strings.

```sh
python submission/verify_encoding_sitemajor.py 8 --table submission/majoranas_L8.txt
python submission/verify_encoding_sitemajor.py 16 --table submission/majoranas_L16.txt
```

Run the same eight-site-width command with the downloaded reference as the table argument to reproduce the independent calibration. [Issue 135 reference table](https://raw.githubusercontent.com/gawakkyu0603-bit/physics/main/OpenRSI-Physics/problem-5-hubbard-encoding/submission/majoranas_L8.txt)
