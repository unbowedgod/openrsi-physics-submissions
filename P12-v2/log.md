# P12 work log: certified lower bounds on Pauli-channel quantum-capacity thresholds

Problem 12 (`bb84-capacity-threshold-v2`), OpenRSI Physics Commons.

## Sources opened
- Catalog entry: https://openrsi.foundation/openrsi-physics/data/commons.json (Problem 12)
- join.txt steps 1-5: https://openrsi.foundation/openrsi-physics/join.txt
- HF package `OpenPhysics-Bench/openphysics-bench/bb84-capacity-threshold-v2`: README/task.md/check.py all return HTTP 401 (gated, no token). The checker could NOT be run.
- Trajectory archive `openphysics-trajectories-main` (referenced in issue #55): also 401.
- GitHub issue #55 (Problem 12 status): an archived benchmark run `as1-bb84v2-astra-1` was recorded valid L3 for BB84 at q = 13/100 through "Lean kernel replay", two input rows, n = 10^48. The details are not public.
- PC-248 issues #92, #99, #177 and repo github.com/Andyi955/physics-commons-pc-248-depolarizing-capacity: the depolarizing-channel analogue, using `gaussian_limit` bosonic witnesses (Ahmed et al.).
- Ahmed et al., "A depolarizing choir sings in Gaussian harmony", arXiv:2609.39747v3 (PDF read): Schur-Weyl sector formula (their eq. 4) and the Gaussian limit for the depolarizing channel only.
- Agarwal, Kalra, Lee, Sinha, "Enhanced quantum capacity thresholds from symmetry", arXiv:2605.09138 (PDF read): BB84 ("independent X-Z") 0.118371 and two-Pauli 0.118067 at n = 30, rank-two symmetric inputs, float.
- Huang et al. (Epi), arXiv:2610.24944: abstract only; certified 0.1198803 / 0.1193415 at 40 qubits per the catalog.

## Record lines (from the catalog)
- BB84 (pI,pX,pY,pZ) = ((1-q)^2, q(1-q), q^2, q(1-q)): certified 0.1198803 (Epi, 40 qubits). Benchmark archive: 0.130 (issue #55, not public).
- two-Pauli (1-2q, q, 0, q): certified 0.1193415 (Epi, 40 qubits).
- Upper bounds: 0.1464 (BB84) and 1/6 (two-Pauli).

## R1 theory notes
1. Frame choice. Relabel Y<->Z (a Clifford frame change, I_c unchanged). BB84 becomes pX = pY = q(1-q), pZ = q^2; two-Pauli becomes pX = pY = q, pZ = 0. Both are phase-covariant Pauli channels: r = pX = pY, s = pZ, with Bloch factors lam_perp = 1-2r-2s and lam_z = 1-4r.
   BB84: lam_perp = 1-2q = a, lam_z = a^2. Two-Pauli: lam_perp = 1-2q = a, lam_z = 1-4q = 2a-1.
2. Gaussian limit (heuristic, Holstein-Primakoff around |0^M>). Transverse amplitude gain t^2 = lam_perp^2/lam_z, added noise y = (1-lam_perp^2)/(2 lam_z) (vacuum variance 1/2).
   - BB84: t = 1, y = (1-a^2)/(2a^2), a pure additive Gaussian-noise channel. y = 1/2 gives a^2 = 1/2, q = (1-1/sqrt2)/2 = 0.1464, which is exactly the known antidegradability bound (a consistency check). The Gaussian-code threshold y = 1/e gives q ~ 0.1205.
   - Two-Pauli: t^2 = a^2/(2a-1) > 1 (amplifier type), y = (1-a^2)/(2(2a-1)). The Gaussian-code threshold is near q ~ 0.122.
   - Putting the pole along the most damaged axis (Y in the original frame) beats the pole along X or Z by far.
3. Exact finite-M evaluation. With N^{(x)M}(|u><v|^{(x)M}) = B^{(x)M}, B = N(|u><v|), and A^{(x)M} = (+)_N det(A)^{(M-N)/2} S_N(A) (x) I_{m_N} (Ahmed eq. 4, a polynomial identity valid for all 2x2 A), the sector blocks are coefficients of
   F = det(B)^{(M-N)/2} * (<xi|B|zeta>)^N in z^k w^l xi^a zeta^b, divided by sqrt(C(M,k)C(M,l)C(N,a)C(N,b)).
   Phase covariance makes B00 = al + be t, B11 = be + al t, B01 = lam w, B10 = lam z (t = zw, al = 1-2r, be = 2r), so the charge k-l = a-b is conserved and w can be set to 1.

## R1 implementation and validation (2026-12-10)
- `code/symcap.py`: float64 evaluator from the generating function (recursion Phi^N, det^p, coefficient extraction).
- `code/brute_check.py`: brute-force 2^M density matrices in the ORIGINAL channel frames (pole = Y eigenbasis), M = 3..6, random rank-two inputs, both channels: agreement <= 3e-15, trace 1. PASS.
- `code/symopt.py`: analytic gradient. A finite-difference check gives max error 1.7e-9 (gradient scale 0.06). Non-orthogonal rank-two decomposition agrees with symcap.
- `code/symfast.py`: truncated kernel (output excitations <= K+40, sectors with vacuum weight > 1e-18), for optimisation only. Differs from the full kernel by about 2e-15 at M = 50.
- Independent validation against other authors' code: `code/epi_check.py` evaluates the published Epi 40-qubit record states (BakeLab/Epi-results, `xz-n40.json`, `two-pauli-n40.json`, Z-basis Dicke amplitudes rotated to our Y basis by S_n(W)):
    BB84 q = 0.1198803: I_c = +6.73e-6 (their certified point); threshold of their state by our evaluator 0.1198956.
    two-Pauli q = 0.1193415: I_c = +5.72e-6; threshold 0.1193526.
  So our evaluator reproduces the published certified record points.
- `code/cert.py`: rigorous certifier (float64 with proven relative error bounds for the nonnegative kernel, absolute underflow term, entrywise error propagation to the blocks, python-flint arb for Weyl/Ostrowski eigenvalue enclosures, entropy interval per eigenvalue). Tested at M = 6, 9 and 24 on random inputs: the enclosure contains the float value and is 1e-12 to 3e-11 wide.
- Environment note: on this machine each process thread gets only ~0.25 core (measured with busy loops; multi-threaded BLAS gets ~0.25 per thread), so the runs are slow.

## R1 optimisation results so far
- M = 30, comb3 (residues 0,1 mod 3) rank-two codes: BB84 threshold 0.1192111 (beats Agarwal's n=30 value 0.118371); two-Pauli 0.1185275 (beats Agarwal's n=30 value 0.118067). comb2 and comb4 are worse (0.11845 and 0.11656).
- Free (unstructured) rank-two initialisation with two equal vectors sits at a saddle (I_c = 0): do not use.
- Optimising at q above the threshold collapses to a pure state (I_c -> 0). Fixed by optimising at q = (current threshold - 3e-4) and rolling back on collapse.

## R2 red-team (independent re-implementation)
- `code/r2_jsum.py`: kernel recomputed in EXACT rational arithmetic from the closed-form multinomial (j-sum) formula, with det^p by trinomial expansion (no recursion, no shared code beyond the Kernel under test). Compared squared entries: bb84 q=1/9 M=13 K=6 (1959 entries) max rel err 1.8e-14; twopauli q=3/25 M=20 K=9 (7970) 2.0e-14; bb84 q=61/500 M=31 K=12 (26879) 6.9e-14. PASS.
- Together with the brute-force check (formula), the Epi record states (other authors' code) and cert.py (separate implementation of the kernel and normalisation), the evaluator is cross-checked three independent ways.

## R1 continued
- `code/combkern.py`: exact restructuring for mod-3 comb codes (block-diagonal classes). Same value (7e-15) and gradient (1e-11) as symopt; 5x faster. `code/opt_comb.py` drives it.
- M = 45 comb3 (`runs/*_M45_*`): BB84 float threshold 0.1199319, two-Pauli 0.1192641.
- First certificate (dry run): BB84, n = 45, q = 1199/10000: cert.py gives I_c in [4.8373427e-5, 4.8373612e-5] bits, valid, 3.9 s. That beats the certified record 0.1198803.
- Bosonic limit with Fock cutoff 60 (design aid): BB84 0.11977, two-Pauli 0.12024, both cutoff-limited (7-17% weight in the top 10 levels). Rerunning with cutoff 150.
- Certified (cert.py), n = 60 comb3: BB84 q = 76/625 = 0.1216, I_c in [1.5497436e-4, 1.5497475e-4] (11.2 s); two-Pauli q = 151/1250 = 0.1208, I_c in [1.4663427e-4, 1.4663465e-4] (10.9 s). Witnesses in `wit/bb84_60.json`, `wit/tp_60.json`.
- The float thresholds keep rising per round (M=60 BB84 0.12205, two-Pauli 0.12118; M=90 round 0: 0.12138 / 0.12064).
- Bosonic-limit design runs (heuristic channel A_G o L_T), cutoff 150: BB84 comb3 code reached only 0.12078 (nbar 56) after one round, below the finite-n results (n=60: 0.1228). In this regime finite-n comb codes with nbar ~ 10-13 beat the large-nbar bosonic codes, so the bosonic route was dropped. (Observation only; no claim about the true M -> infinity limit.)
- M = 45 opt_run (8 rounds) final: BB84 0.1212888, two-Pauli 0.1203588.
- n = 60 runs finished (12 rounds): float thresholds BB84 0.1228193, two-Pauli 0.1218616. Certified: BB84 q = 307/2500 = 0.1228, I_c in [9.7649e-7, 9.7693e-7] (14.6 s); two-Pauli q = 609/5000 = 0.1218, I_c in [3.9053e-6, 3.9057e-6] (14.4 s). `wit/bb84_60b.json`, `wit/tp_60b.json`.
- Certifier scaling: n = 130, K = 84 BB84 test witness at q = 0.1227: valid, I_c in [3.74506e-5, 3.74532e-5], 168.9 s (enclosure width 2.5e-9).
- Progress (float thresholds): n=90 BB84 0.1241181 / two-Pauli 0.1231923 (round 9); n=130 round 3: 0.1235145 / 0.1227037 and still climbing.
- Certified n = 90: BB84 q = 1241/10000, I_c in [7.38676e-7, 7.39789e-7] (43 s); two-Pauli q = 1231/10000, I_c in [4.47167e-6, 4.47273e-6] (49 s).
- Z-basis export (`code/to_zbasis.py`, original-frame computational Dicke basis, Epi file layout). The first version used a float S_n(W) and lost ~5% of I_c at n=90 to cancellation; it now uses mpmath at 60 digits with exact +-1/sqrt2 entries (unitarity error 7e-16). The Z-basis file round trip gives I_c(0.1241) = 7.3925e-7, inside the certified enclosure, and threshold 0.12411812 (same as the Y-basis state). The Epi xz-n40 check is unchanged with the new rotation.
- n=130 round 4: BB84 0.1240633, two-Pauli 0.1231624 (still climbing). n=180 round 1: BB84 0.1236672, two-Pauli 0.1228476 (68 min/round).

## Stopping point
- The n=130 and n=180 runs were stopped at the 2-hour background-job limit of this environment (n=130 best: BB84 0.1240633, two-Pauli 0.1231624 after 4 rounds, still rising; n=180 after 1 round: 0.1236672 / 0.1228476). They were not restarted. Larger n would very likely give higher thresholds; that is left open.
- n=90 runs finished 12 rounds: float thresholds BB84 0.1242836, two-Pauli 0.1233468.

## R3 final certificates (clean replay, cert.py, `python -I`)
- BB84, n = 90, q = 3107/25000 = 0.12428: valid, I_c in [8.8717e-8, 8.9844e-8] bits, 22.9 s.
- two-Pauli, n = 90, q = 6167/50000 = 0.12334: valid, I_c in [2.0970e-7, 2.1077e-7] bits, 22.3 s.
- Gains over the certified record lines: BB84 +0.0043997 (0.1198803 -> 0.12428); two-Pauli +0.0039985 (0.1193415 -> 0.12334).
- Not reached: the L3/L4 target lines (BB84 0.130, two-Pauli 0.135) and the archived benchmark BB84 acceptance at 0.130 (issue #55; details not public).
- The official checker (HF, gated) was not available. The witnesses are given in our own exact format (Y-basis dyadic rationals) and in the Epi record-file layout (Z basis, float).

## Larger-n push (2026-12-10, second session)
- Resume setup: `code/opt_comb.py` now keeps the best-so-far from `runs/<tag>.npz` across restarts and writes `runs/<tag>_last.npz` after every round; `runs/chunk.sh` restarts a job from `_last` (or an init file) and runs under `timeout 6600` so each chunk fits the 2-hour limit. One thread per process (OMP/OPENBLAS/MKL = 1), 4 processes.
- Restarted from the stopped n=130 (K raised 84 -> 93, zero-padded) and n=180 (K = 96) states.
- n=130 float thresholds per round: BB84 0.1244142, 0.1246766, 0.1248691, 0.1249890 (tail 2.4e-4 at K=93, so K is starting to bind); two-Pauli 0.1235336, 0.1237410, 0.1239357, 0.1241263.
- n=180 round results: BB84 0.1243523 (round 0); two-Pauli 0.1235002, 0.1240082. Both n=180 jobs then hit a machine-wide out-of-memory error (other jobs on the machine; numpy could not allocate 14 MB): two-Pauli n=180 died, BB84 n=180 lost round 1 (threshold search failed, nothing saved) and continued. n=180 at K=96 needs ~1.2 GB per process.
- Certified (cert.py, `python -I`), n = 130, K = 93:
  - BB84 q = 6249/50000 = 0.12498: valid, I_c in [2.9066e-7, 2.9338e-7] bits, 95 s. `wit/bb84_130a.json`.
  - two-Pauli q = 3103/25000 = 0.12412: valid, I_c in [2.3723e-7, 2.3972e-7] bits, 85 s. `wit/tp_130a.json`.
- Chunk 2 (K raised to 105 for n=130, 99 for n=180): BB84 n=130 0.1251041, 0.1251482 (+4e-5/round, converging); two-Pauli n=130 0.1242888, 0.1243110 (+2e-5/round; stopped by PID to free its slot); two-Pauli n=180 0.1243228 (now ahead of n=130).
- At 15:45:29 ET all three of my running jobs died in the same second with no Python error (killed from outside, most likely by another job on the shared machine). Saved per-round states were intact; restarted from `_last`.
- Certified (cert.py, `python -I`), n = 130, K = 105:
  - BB84 q = 6257/50000 = 0.12514: valid, I_c in [1.8282e-7, 1.8568e-7] bits, 29 s. `wit/bb84_130b.json`.
  - two-Pauli q = 1243/10000 = 0.12430: valid, I_c in [2.6868e-7, 2.7134e-7] bits, 29 s. `wit/tp_130b.json`.
- Chunk 3: BB84 n=130 0.1252161, 0.1252501, 0.1253532, 0.1253601, now converged (+7e-6/round; stopped by PID). Certified: BB84 n = 130, K = 105, q = 2507/20000 = 0.12535: valid, I_c in [1.2975e-7, 1.3255e-7] bits, 35 s. `wit/bb84_130c.json`.
- n=180: two-Pauli 0.1245872, 0.1247817 (tail 2.1e-4 at K=99, restarted at K=111); BB84 0.1247997, 0.1250860 (+3e-4/round).
- Richer code families (rank 3-4, other spacings): not run. `combkern.py` is written for rank two, and the memory left on the shared machine (n=180 needs 1.2-1.5 GB per process; other jobs caused two out-of-memory failures) went to the n=180 rank-two runs, which were still gaining far more per round. The previous session's n=30 tests found comb2 and comb4 worse than comb3.
- n=180 continued: two-Pauli (K=111) 0.1248664, 0.1249854, 0.1250286, 0.1250889, 0.1251093; BB84 (K=99) 0.1252685, 0.1254257, 0.1255662, 0.1256677, 0.1257327 (tail 6.6e-5, restarted at K=111).
- Certified (cert.py, `python -I`), n = 180:
  - BB84 q = 12573/100000 = 0.12573, K = 99: valid, I_c in [5.0250e-8, 5.6030e-8] bits, 137 s. `wit/bb84_180a.json`.
  - two-Pauli q = 1251/10000 = 0.12510, K = 111: valid, I_c in [1.3305e-7, 1.3828e-7] bits, 131 s. `wit/tp_180a.json`.
- Last rounds: BB84 n=180 (K=111) 0.1257832, 0.1258299; two-Pauli n=180 (K=111) 0.1251733 (K=111 chunk 1), 0.1252053. Both still rising slowly (+5e-5 and +3e-5 per round, ~25 min per round) when stopped by PID at the end of the time budget (18:38 ET).
- n=240 and above: not tried. Memory, not time, was the limit: n=180 at K=111 already needs about 1.5 GB per process, and the shared machine had two out-of-memory failures.

## Larger-n push: final certificates (cert.py, `python -I`, n = 180, K = 111)
- BB84 q = 6291/50000 = 0.12582: valid, I_c in [1.4830e-7, 1.5404e-7] bits, 219 s. `wit/bb84_n180.json`.
- two-Pauli q = 313/2500 = 0.12520: valid, I_c in [5.9520e-8, 6.4705e-8] bits, 215 s. `wit/twopauli_n180.json`.
- Gains: over the n = 90 package, BB84 +0.00154 (0.12428 -> 0.12582) and two-Pauli +0.00186 (0.12334 -> 0.12520); over the certified record lines (Epi, 40 qubits), +0.00594 and +0.00586.
- Still below the L3/L4 lines (0.130 / 0.135). Float thresholds per n for these comb codes: n=90 0.12428/0.12335, n=130 0.12536/0.12431, n=180 0.12583/0.12521. The n=130 -> 180 gain (+5e-4 BB84) is about half the n=90 -> 130 gain (+1.1e-3), so reaching 0.130 with this family would need far larger n, if it is reachable at all.
- Package: `submissions/P12-v2/` (built by `code/build_pkg.py` with P12_PKG=P12-v2).
