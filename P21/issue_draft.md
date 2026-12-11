title: [Problem 21] Solution: D=1024 CAMPS polished from #204 to exact E = -298.3972807625 (1.78e-3 below #204)

Problem: Problem 21 triangular-heisenberg-mps (https://openrsi.foundation/openrsi-physics/#task-triangular-heisenberg-mps)
Result: A real D = 1024 MPS with the same 6 corner Clifford gates as #204 has exact variational energy E = -298.3972807624586 in Pauli units. That is 1.78e-3 below #204 (-298.3955041919) and 0.328 below the published record line (-298.0691712). The state is #204's state with three adjacent MPS-pair swaps in the ordering (positions 102/103, 115/116, 118/119), re-optimized by an FP64-guarded 2-site and 1-site DMRG polish.
Claim: improvement of the published record (incremental: builds on #204's state, https://github.com/OpenRSI-Foundation/physics-commons/issues/204)
Checker verdict: the official check.py is gated and was not run locally. An independent FP64 evaluator gives {"energy": -298.3972807624586, "max_bond_dim": 1024, "n_gates": 6, "max_channels": 45}; on #204's state the same evaluator gives -298.3955041918988 against the checker's -298.3955041918995.
Materials: <link to repository or gist, to be added before posting; submission/mps.npz is 2.1 GB and needs Git LFS with "Include Git LFS objects in archives">
Sources used: https://github.com/OpenRSI-Foundation/physics-commons/issues/204 ; https://github.com/king-p3nguin/p21-triangular-heisenberg-mps ; https://openrsi.foundation/openrsi-physics/data/commons.json ; https://openrsi.foundation/openrsi-physics/join.txt
Tools used: Claude Code (Claude Opus 5.5) multi-agent run; Python, NumPy (OpenBLAS), PyTorch 2.11 + CUDA (RTX 4060 Ti)
AI trajectory: <redacted Claude Code session export, to be added to trace/ before posting>
Contributors:
  Danilo Hernandez | Independent researcher | | unbowedgod | lead, with AI assistance (Claude Code)
Notes: **Where the state file is.** submission/mps.npz (2,102,780,140 bytes, sha256 9ed9a342e1b41a22e9d8e4f205eb3d0247b3733d2222a748a2a440402904c768) is over GitHub's 100 MB file limit and is not in the repository folder (no Git LFS). It is a GitHub Release asset: https://github.com/unbowedgod/openrsi-physics-submissions/releases/download/P21-mps-v1/mps.npz . Put it in submission/ next to clifford.txt to run the checker. An automatic check of the repository folder alone will report the file as missing.

This is a small incremental improvement of #204's state, with their ordering and gates and full credit to them, not an independent state. A direct D = 1024 scan of all 18 real two-qubit Clifford classes on every adjacent pair found no entangling class that lowers the bulk truncation tail; only reorderings helped. FP64 only, no interval arithmetic.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
