# Problem 6 (p1-magic-distillation-v2) work log

Started 2026-12-10 (ET evening). Solver: Claude Code (Claude Opus 5.5), autonomous research agent run for Danilo Hernandez.
Limits: at most 4 cores and 3 GB per job; stop processes only by PID.

## 0. Sources opened

- Catalog entry: `cache/commons.json`, problem no 6 (saved as `problem6.json`).
- HF package `OpenPhysics-Bench/openphysics-bench`, path `tasks/p1-magic-distillation-v2`: the file
  TREE is public (README, instruction.md, task.md, tests/check.py, tests/judge.py ...), but every file
  download returns HTTP 401 (gated, no HF token). So task.md and check.py were NOT read. The exact
  submission format is inferred from the public submissions below.
- GitHub issues #270 and #274 (Denis Titov), read in full with comments (`refs/issue_*.json`).
  Both are negative/obstruction results, Checker-accepted, grade B:
  - #270: polytope P = conv(6 Pauli poles, 8 corners (+-1,+-1,+-1)/sqrt7) is invariant under every
    postselected stabilizer reduction with <= 9 inputs. So beating sqrt(3/7) needs >= 10 inputs.
  - #274: extends to <= 11 inputs (1,274,068 connected 12-vertex LC graph classes): need >= 12 inputs.
  - Their protocol.json format (the official control, verdict valid A/L1, score -0.6547):
    `{"stabilizers":["+XZZXI","+IXZZX","+XIXZZ","+ZXIXZ"],"r0":"0.6547"}`.
    Checker message: "n=5: r_out > r and P_succ > 0 certified exactly on r in [6547/10000, 1);
    output orientation (-1, 1, 1); r0 = 6547/10000". Checker SHA-256 (per Titov README)
    78667b985896e5d331cac9178c6f6a975b08a179de2130993ead67383bb8b909.
  - Titov proof.md: five-qubit map t' = (10t^3 - 6t^5)/(1 + 15t^4), t = r/sqrt3, fixed point 1/sqrt7.
- Kalra and Prakash, arXiv:2501.10163v3 (HTML, saved as refs/kp_v3.txt): signed weight enumerators;
  M3 (GF(4)-linear) codes have signs fixed by Rall's rule lambda(P) = i^wt(P); only n = +-1 mod 6
  work; exhaustive search of all [[n,1]] M3 codes n < 20 finds nothing above the 5-qubit code;
  Appendix B lists putative (existence unknown) enumerators for n = 23..35 with higher thresholds.

## 1. Plan

Necessary condition for any r0 < r* = sqrt(3/7): r_out(r*) > r*. Screening objective
f = r_out(r*) - r* (exact at r*; certified later on the whole interval).
Families not covered by earlier exhaustive work:
 (a) M3 codes with some inputs at the antipodal T state (T1 = -(1,1,1) corner) ("twisted M3"),
     including n = 15, 21, 27, which untwisted M3 codes cannot use;
 (b) M3 codes from Hermitian self-dual GF(4) codes of length 24, 26, 30 (n = 23, 25, 29);
 (c) general (non-M3) graph-state Choi tensors on 13..16 vertices, random + local search
     over graph and the 8 input corner orientations.

## 2. Attempts

### 2.1 Reference evaluator (code/stab.py) - R1
Exact signed weight enumerators by enumerating the stabilizer group with phase tracking
(i^k X^x Z^z, Hermitian letters), logical X,Z found by GF(2) nullspace; Y = iXZ.
Five-qubit control (+XZZXI,+IXZZX,+XIXZZ,+ZXIXZ): W_I = 1+15t^4, s.W = 30t^3-18t^5 with s=(-1,1,1),
i.e. t' = (10t^3-6t^5)/(1+15t^4): matches Titov proof.md and the checker's orientation (-1,1,1).

### 2.2 Choi evaluator + converter (code/choi.py)
Protocol = (N-qubit stabilizer state psi, output j, input corners). Converter rotates every input corner
to (1,1,1) by a proper octahedral rotation and returns checker-format stabilizer strings.
Hexacode Choi state (Rall-rule signs, validated on the whole group) -> converted code
[+XIZXZ,+ZIYZY,+IXZZX,+IZYYZ] -> stab.py gives exactly the five-qubit polynomials.

### 2.3 Twisted-M3 family scan (code/m3scan.py float, code/m3exact.py exact int64)
Family: C Hermitian self-dual GF(4) code of length N (Munemasa-Harada database, downloaded
refs/munemasa/*.magma: all codes N<=20, 723 codes with d=8 at N=22), output coordinate j, each input
fed T (eps=+1) or the antipodal T-perp (eps=-1). Output (L,L,L)/D by M3 symmetry.
All 2^(N-1) eps patterns at once by Walsh-Hadamard transform over support masks.
Cross-check (xcheck_m3.py): 18 random (code,j,K) cases, fast scan vs choi_polys vs converted code
through stab.py: max abs diff 1.1e-15.
Float results (ratio = |L|/(t* D), >1 needed):
  N=4..16: max ratio exactly 1 (pass-through / five-qubit sub-blocks), none > 1.
  N=18 (245 codes, all outputs, all 2^17 twists): none > 1 (max 1 + 5e-14 float noise at equality).
Exact version: everything is rational at t* because all weights are even: compare 7|L''| with D''
in int64 with P = 7^(N/2) scaling (overflow guard asserted).

### 2.4 Analytic side-check (code/gleason.py, gleason_lp.py)
For untwisted transitive codes the r* condition reduces to p = P(-1), q = P'(-1) of the Gleason
polynomial (z(u*) = -1 exactly at u* = 1/7): ratio>1 iff q>0 (with 6mp+28q>0) or q < -3mp/10.
Hexacode: p=10, q=-9, m=3: equality. LP with only A_w >= 0 is too weak (it allows N=12, which
Titov's exhaustive result excludes), so it was not used as a guide.

### 2.5 General graph annealer (code/graphsa.py)
Evaluates any graph-state Choi tensor with all 8 corners per input; verified on the 6-vertex wheel
(max ratio 1 = five-qubit code) and against choi_polys on 20 random graphs (err 2.7e-15).
Short SA test at N=13: optimum found = 1.0 (trivial pass-through/5-qubit sub-blocks).

### 2.6 Exact twisted-M3 scan, all lengths (code/m3exact.py, 4 detached slices, one core each)
Integer comparison 7|L''| vs D'' with P = 7^(N/2) scaling, all codes, all outputs j, all 2^(N-1) patterns.
| N | codes | cases | beat | tie | nonpos | best ratio < 1 |
| 4-12 | 21 | 274,848 | 0 | 65,600 | 0 | 221/239 |
| 14 | 21 | 2,408,448 | 0 | 389,468 | 0 | 221/239 |
| 16 | 55 | 28,835,840 | 0 | 2,959,984 | 0 | 1831/1885 |
| 18 | 245 | 578,027,520 | 0 | 26,607,112 | 0 | 1831/1885 |
| 20 | 3427 | 35,934,699,520 | 0 | 365,752,096 | 0 | 14837/14999 (code 3417, j=2) |
| 22e (d=8) | 723 | 33,357,299,712 | 0 | 0 | 0 | max 137/197 (code 237, j=13) |
Total 69,901,545,888 cases, zero beats. Wall time per slice: N=20 about 32 min, N=22e about 42 min.
Best-below sequence 25/31, 221/239, 1831/1885, 14837/14999 (N = 8, 12, 16, 20): deficit 2*3^(k+1)/D_k,
D_k = 8 D_(k-1) - 3^(k+1) = (146*8^k + 9*3^k)/5. Tends to 1 like (3/8)^k; observed pattern only.

### 2.7 R2: independent re-implementations
- xcheck_dense.py: dense state vector by projection (stabilized + M3-invariant checked), 14 cases N=12..16,
  max |dense - exact| = 4.4e-16.
- xcheck_gen.py: generic stabilizer evaluator vs choi_polys on 15 random LC-graph states: 1.3e-15.
- Hexacode loop networks with random Clifford twists (net_search.py, non-M3): C4 (n=15) 0.8286,
  theta (n=13) 0.8254, K4-e (n=13) 0.6631, C5 (n=19) 0.98778. Block coordinate ascent (block_opt.py,
  c5_focus.py) on the best C5 configuration: every one of the 20 outputs converges to 0.9877763525. Below 1.

### 2.8 R3: clean exact replay (replay_r3.py)
Signs by exact group multiplication (weight rule on generators only), pattern sums as explicit +-1 sums.
Full N <= 12: identical counts (beat 0; ties 32, 204, 1328, 8404, 55632). Sampled 480/480/320/240 triples at
N = 14/16/18/20: all exactly equal to the WHT pipeline. "R3 replay OK".
Sign check (signcheck.py, every code of every length 4..22e): generators independent and commuting, all 2^N
group elements obey Rall's rule; 4,492 codes, 0 violations. A tampered generator sign is detected.
(First version used np.unique over 2^N elements and was too slow at N=20/22; stopped by PID and replaced by a
GF(2) rank check, which proves the same distinctness.)

### 2.9 Control certificate (code/cert.py, exact SymPy)
Five-qubit control r0 = 6547/10000: valid, orientation (-1,1,1), G = -3t(3t^2-1)(7t^2-1). r0 = 0.6546: rejected.
Official checker not run (gated, HTTP 401); the #270 materials report valid A/L1, score -0.6547 for the same file.

## 3. Conclusion (2026-12-11, about 3 AM ET)

No code beating sqrt(3/7) was found. Verdict: PARTIAL (negative result).
Proved (computer-assisted, exact, relying on the completeness of the Harada-Munemasa classification):
every [[n,1]] round from a Hermitian self-dual GF(4) code of length N <= 20 (n <= 19), with any output and any
T/T-perp input pattern, and every such round from the 723 length-22 codes with d = 8, has r_out(r*) <= r*,
so none has threshold below sqrt(3/7).
Not proved / not covered: non-M3 codes with 12 <= n <= 29 (only weak heuristics, best 0.98778);
length-22 codes with d < 8; lengths 24-30 (n = 23..29), including the putative Kalra-Prakash Appendix B
enumerators, whose existence is open. Package: this folder.
