# Problem 45 | Benzene selected CI

The one-million-determinant wavefunction gives a variational energy of **-231.47798656790587 Eh** for 30 active electrons in 108 spatial orbitals. Its correlation energy is **-756.167436906 mEh** relative to the printed RHF value of -230.721819131 Eh. Using the integral-derived RHF value of -230.72181914359788 Eh gives -756.167424308 mEh.

| File in submission | Contents | Bytes |
|---|---|---:|
| wf_1m.npz | Determinant bit strings, coefficients and solver energy | 15,226,450 |
| orbitals.npy | Real 108 x 108 orbital rotation | 93,440 |

The [original R2 receipt](check_output.txt) identifies the files by their pre-export names and SHA-256 digests. Both exports are byte-identical to the certified originals.

## Reproduce the energy

From `submission`, use Python with NumPy, a C++20 compiler with OpenMP, and the authors' Git LFS object `FCIDUMP_optSHCIorbs`. The verifier checks its SHA-256, rotates the integrals, checks the determinant occupations and orbital orthogonality, and independently applies the Slater-Condon Hamiltonian. [Integral archive](https://github.com/seunghoonlee89/SI-benzene-paper-DMRG)

```sh
g++ -std=c++20 -O3 -fopenmp -fPIC -shared verify.cpp -o slater_check.so
python verify_variational.py wf_1m.npz --library ./slater_check.so --fcidump FCIDUMP_optSHCIorbs
```

On Windows, compile with LLVM-MinGW clang++ using `-std=c++20 -O3 -fopenmp -shared` and `-o slater_check.dll`. Use the DLL as the library argument and pass the compiler's bin directory with `--dll-directory`.
