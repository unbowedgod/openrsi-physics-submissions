# Problem 21: 12x12 open triangular Heisenberg, D = 1024 MPS with E = -298.3972807625

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/603

**Result.** A real D = 1024 Clifford-augmented MPS (psi = C|mps>, the same 6 corner Clifford gates as issue #204) with
exact variational energy **E = -298.3972807624586** (Pauli units, H = sum over the 385 bonds of XX+YY+ZZ).
That is **1.78e-3 below** the best checked bound so far, -298.3955041919 (issue #204, Kazuki Tsuoka), and 0.328 below the
published record line, -298.0691712 (Moss et al., PRB 112, 134449 (2025)).

**What this is.** An incremental improvement built directly on #204's public state
(github.com/king-p3nguin/p21-triangular-heisenberg-mps, submission/mps.npz, sha256 ea62fb98...d91d8b), with full credit to them.
The site ordering differs from theirs only at MPS positions 102-103, 115-116 and 118-119 (three adjacent pairs swapped), and the Clifford circuit is unchanged.

## Method
1. Wrote my own FP64 evaluator: lattice, Clifford conjugation C^dag H C, and an MPO built as a prefix automaton (`src/p21.py`, `src/eval_energy.py`).
   Self-test: it matches a brute-force complex Pauli-string sum (`src/selftest.py`). On #204's state it gives -298.3955041918988 against their checker's -298.3955041918995, with the same max_channels (45).
2. Scanned all 18 real two-qubit Clifford classes on every adjacent MPS pair of the D = 1024 state (`src/scan_cosets.py`; a pair gate changes only one cut's Schmidt spectrum).
   No entangling class lowers the D = 512 tail at any bulk cut, which confirms #204's finding at D = 1024. Plain SWAPs (reorderings) cut the tail by 8-14% at cuts 102, 115 and 118.
3. Applied those three swaps as relabels of `order` (`src/add_gates.py`), truncated back to 1024 (energy cost +0.0052), and re-optimized on the GPU (`src/gpu_dmrg.py`).
   The re-optimization used FP32 Lanczos, FP64 environments, and an FP64 Rayleigh-quotient accept test on every local update, so the stored energy never goes up.
   Sequence: one 2-site sweep (L->R -298.39651, R->L -298.39669), then one 1-site half-sweep (-298.39728). Run logs are in `runs/`.
4. Re-checked the final state with the CPU evaluator, which is a separate code path (numpy, no torch): -298.3972807624586. The GPU and CPU values differ by 8.5e-13.

## Checker status
The official `tests/check.py` is gated on Hugging Face (401, no token), so it was **not run**. `check_output.txt` holds the independent evaluator's output for this state and for #204's state.
Budget: max_channels 45/96, about 3.65e13 flops (18% of 2e14) by #204's reverse-engineered formula, 6 gates, max bond dimension 1024.
Expected milestone: L3, as for #204.

## Reproduce
```
python src/selftest.py
python src/eval_energy.py submission/mps.npz submission/clifford.txt      # ~30 min on 4 CPU threads, ~3 GB RAM
# from #204's state:
python src/add_gates.py prior_mps.npz clifford.txt sw3.npz sw3.txt 102:SWAP 115:SWAP 118:SWAP
python src/gpu_dmrg.py sw3.npz sw3.txt sw3_2s.npz --mode 2s --sweeps 1 --E0 -298.4
python src/gpu_dmrg.py sw3_2s.npz sw3.txt out.npz --mode 1s --sweeps 1 --E0 -298.4   # result taken after the L->R half
```
1-site updates are accepted only when the FP64 energy decreases, but Lanczos uses FP32 on a shared GPU, so a rerun is expected to land within about 1e-4 of the stored state rather than reproduce it bit for bit. The stored `submission/mps.npz` is the artifact.

## Sources used
- #204: https://github.com/OpenRSI-Foundation/physics-commons/issues/204 and https://github.com/king-p3nguin/p21-triangular-heisenberg-mps (README.md, log.md, src/lattice.py for the checker conventions, submission/).
- Problem statement and record line: https://openrsi.foundation/openrsi-physics/data/commons.json (Problem 21) and https://openrsi.foundation/openrsi-physics/join.txt.
- Record source as cited by the catalog (the paper itself was not opened): M. S. Moss et al., Phys. Rev. B 112, 134449 (2025), https://doi.org/10.1103/nh89-6jmf.

`submission/mps.npz` is 2,102,780,140 bytes (uncompressed float64; keys `order`, `A0`..`A143`, A_k shape (Dl, 2, Dr)).
It is over GitHub's 100 MB file limit and is kept out of Git LFS, so it is **not in this folder**. It is attached to the
repository's GitHub Release `P21-mps-v1`:

    https://github.com/unbowedgod/openrsi-physics-submissions/releases/download/P21-mps-v1/mps.npz
    sha256 9ed9a342e1b41a22e9d8e4f205eb3d0247b3733d2222a748a2a440402904c768

Download it into `submission/` next to `clifford.txt` before running the checker. `submission/mps.npz.sha256` holds the hash.
Only lossless storage keeps the exact energy, and #204's rounded and deflated copy of a state of this size is still
987 MB, so no file small enough for the repository can verify the result.
