# P21 work log: 12x12 open triangular Heisenberg, lowest-energy MPS (D <= 1024)

All times ET (2026-12-10).

## Setup / sources
- Read join.txt (steps 2-5) and the commons.json entry for Problem 21 (status "partial"; record line -298.0691712, Moss et al. PRB 112, 134449 (2025); varbench D=1024 -294.622, D=3000 -296.677).
- HF package `OpenPhysics-Bench/openphysics-bench/triangular-heisenberg-mps`: every file returns 401 (gated, no token). So no task.md or check.py: the checker is NOT run here.
- Prior submission: GitHub issue #204 (Kazuki Tsuoka, king-p3nguin), audited grade A: D=1024 real MPS + 6 corner Clifford gates, E = -298.3955041919 (Pauli units), checker verdict L3, score 37.6416. Public repo king-p3nguin/p21-triangular-heisenberg-mps (README, log.md, src/lattice.py with their reverse-engineered checker budget/Clifford rules, submission via LFS).
- Downloaded their submission/mps.npz via LFS: sha256 ea62fb98...d91d8b (matches issue). clifford.txt: 6 gates.
- Checker semantics taken from their src/lattice.py and log (not from check.py itself): psi = C|mps>, gates in file order, H = sum_bonds XX+YY+ZZ, npz keys {order, A0..A143}, A_k shape (Dl,2,Dr), limits: <=5000 gates, MPO max_channels <= 96 (prefix trie), flops <= 2e14.
- Tried to reproduce bonds.txt sha256 609a37f0... from the lattice (h/v/(x,y)-(x+1,y+1) bonds, many text formats): no match (format unknown). Lattice validated instead by energy agreement with their checker-verified state (below).

## Machine
- i7-13700F, 24 logical, ~17 GB RAM free, shared. numpy/OpenBLAS 4 threads: ~50 GFLOPS (FP64).
- RTX 4060 Ti 16 GB (shared): torch 2.11+cu128 in .venv: FP32 8.2 TFLOPS, FP64 0.25 TFLOPS.

## Code (own, independent of #204)
- p21.py: lattice, Clifford conjugation C^dag H C via 4x4 matrix tables, real MPO by prefix automaton (Y = i*y, odd-Y strings dropped: zero on real states), FP64 energy.
- selftest.py: MPO energy == brute-force complex Pauli-string sum on random D=3 MPS with 9 gates (incl. S, SWAP) to 1e-9; 2-qubit gate conventions checked against explicit matrices. PASS.
- eval_energy.py: CPU FP64 energy of mps.npz + clifford.txt (independent path from the GPU code).
- gpu_dmrg.py: torch DMRG, FP32 Lanczos, FP64 environments, FP64 Rayleigh-quotient accept test per local update (monotone), envs spilled to disk; 1-site (QR gauge) and 2-site (SVD truncation to dmax) modes.
- Test: random D=24 state, 2x 2-site + 1x 1-site sweeps: -285.56231052313 GPU == CPU eval_energy -285.56231052313177. max_channels 45 (matches #204's checker value 45).

## Runs
- 10:55 CPU eval_energy.py on #204 state: E = -298.3955041918988 (checker in #204: -298.3955041918995; |diff| 7e-13), max_channels 45 (checker: 45), 1997 s. => evaluator reproduces the checker.
- 11:03 gpu_dmrg.py 1-site polish of #204 state, FP64 accept test. GPU FP64 init energy -298.3955041830 vs #204 checker -298.3955041919 (diff 9e-9): lattice, gate convention and MPO confirmed.
  - half-sweep 1 (L->R, 952 s): E = -298.3956215339, dE = -1.17e-4, 135/143 updates accepted. => #204 state is converged w.r.t. 1-site polish; polish alone is not a meaningful contribution.
  - stopped at 12:00 (gain too small to matter; freed GPU).
- 11:35 scan_cosets.py (finished ~13:00): 18 real 2-qubit Clifford classes (group order 1152 mod sign), for every adjacent MPS pair of the D=1024 state: discarded weight at cut k for D=1024/512 after G^dag (a pair gate changes only cut k).
  - Result: no entangling real Clifford class lowers the D=512 tail at any bulk cut of the #204 state; the only gains are SWAP (= reordering): t512 x0.87 at k=115, x0.86 at k=118, x0.92 at k=102, x0.92 at k=19. Entropy gains from CZ.H / CX only at the two chain ends (cuts 0 and 142, where t512 = 0 anyway). Confirms #204's finding (bulk 120-degree state is not Clifford-disentanglable pairwise) at D=1024 directly.
- add_gates.py: absorbs G^dag into the MPS (prepends G to clifford.txt; a lone SWAP becomes a relabel of `order`). Test: energy unchanged to 1e-13 on D=24 state.
- 12:10 experiment: 3 relabel-SWAPs (k=102,115,118) on #204 state, then one 2-site FP64-guarded sweep at D=1024 (run_sw3.out).
  - SWAP+truncate to 1024: discarded weight 2.4e-4, E -298.3902970 (+0.0052).
  - 2-site L->R (2700 s, 35/143 accepted): E = -298.3965094835 (1.0e-3 below #204).
  - 2-site R->L (2579 s, 21/143 accepted): E = -298.3966928604.
  - 1-site L->R (868 s, 133/143 accepted): E = -298.3972807625 (GPU FP64). Checkpoint saved.
  - 1-site R->L crashed with host MemoryError while loading an environment (shared box ran out of RAM); the saved checkpoint is unaffected.
- 15:29 R2 independent check (CPU numpy eval_energy.py, no torch, no GPU): E = -298.3972807624586, norm 1.0000000000000033, max bond dim 1024, 6 gates, max_channels 45. GPU vs CPU |diff| = 8.5e-13.
  - Improvement over #204 (checker -298.3955041918995): dE = -0.0017765706.
  - Budget (formula as reverse-engineered in #204's src/lattice.py): max_channels 45/96, flops 3.648e13 (18.2% of 2e14), 6 gates <= 5000.
  - Only MPS positions 102,103,115,116,118,119 of `order` differ from #204; clifford.txt is byte-identical to #204's.

## R3 / limits (honest)
- The official check.py is gated (401) and was NOT run. Evidence the evaluator equals the checker: on #204's state it gives -298.3955041918988 vs the checker's -298.3955041918995 (7e-13), and the same max_channels 45. The margin over #204 (1.8e-3) is ~1e9 times that agreement. No interval-certified arithmetic was used; FP64 only.
- Lattice/bond file: own construction (h, v, (x,y)-(x+1,y+1) bonds, site = 12x+y); sha256 of bonds.txt not reproduced (file format unknown); validated by the energy match above.
- Size of result: 1.8e-3 in Pauli units (6e-6 relative). This is an incremental polish of #204's state (their ordering, their gates), not an independent state. Not tried: from-scratch D=1024 runs in new orderings (each costs hours on the shared GPU), further SWAP rounds (diminishing: ~1e-3 per 1.5 h round).
- SU(2)-symmetric DMRG (suggested in the brief) was not used: the checker counts the dense bond dimension, and #204 measured that symmetry-broken real MPS beat U(1)/SU(2) DMRG by 3.5-4.8 at matched dense D; nothing here contradicts that.
