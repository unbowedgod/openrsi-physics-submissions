# Problem 6: no M3-code round with T/T⊥ inputs and at most 19 inputs beats √(3/7)

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/534

This is a partial (negative) result for Physics Commons Problem 6, `p1-magic-distillation-v2`
(<https://openrsi.foundation/openrsi-physics/#task-p1-magic-distillation-v2>). It claims no new threshold. The
submitted protocol is the standard five-qubit control.

## Result

Let C be a Hermitian self-dual GF(4)-linear code of length N. Its stabilizer state |C⟩ is invariant under the
transversal order-three Clifford M3 (X → Y → Z → X). Letters map as 1 → X, ω → Z, ω² → Y, and signs follow
Rall's rule λ(c) = (−1)^{wt(c)/2} (Kalra–Prakash, Theorem 1). Read |C⟩ as a Choi state, with one coordinate j
as the output and the other n = N − 1 coordinates as inputs. Feed each input one of the two M3-invariant
T-type states of the same purity r: T has Bloch vector +r(1,1,1)/√3 and T⊥ has −r(1,1,1)/√3, in any pattern.

T⊥ is the image of T under a single-qubit Clifford (a proper rotation of the octahedron). So every
(code, output, pattern) triple is an ordinary [[n,1]] stabilizer code fed n copies of ρ_T(r), in the checker's
format; `code/choi.py` converts it. With all inputs T, these are exactly the [[n,1]] M3 codes that Kalra and
Prakash search, obtained by shortening a self-dual code at one coordinate. They restrict to n ≡ ±1 (mod 6),
because otherwise the all-T success probability vanishes on pure inputs. The scan here also covers
n ≡ 3 (mod 6) (n = 9, 15, 21), where mixed patterns give rounds with nonzero output; for example the ratio
1831/1885 below occurs at n = 15.

**Claim (computer-assisted, exact integer arithmetic).** At the record point r* = √(3/7) (t* = r*/√3 = 1/√7),
every round listed below has twirled output r_out(r*) ≤ r*, with success probability > 0. A threshold
r0 < √(3/7) requires r_out(r*) > r*, because r* lies in [r0, 1). So none of these rounds improves the record.

| N | inputs n | codes | (code, output, pattern) cases | r_out > r* | r_out = r* | largest ratio < 1 |
|---|---|---|---|---|---|---|
| 4–12 | 3–11 | 21 | 274,848 | 0 | 65,600 | 221/239 |
| 14 | 13 | 21 | 2,408,448 | 0 | 389,468 | 221/239 |
| 16 | 15 | 55 | 28,835,840 | 0 | 2,959,984 | 1831/1885 |
| 18 | 17 | 245 | 578,027,520 | 0 | 26,607,112 | 1831/1885 |
| 20 | 19 | 3,427 | 35,934,699,520 | 0 | 365,752,096 | 14837/14999 |
| 22, d = 8 only | 21 | 723 | 33,357,299,712 | 0 | 0 | max 137/197 |
| **total** | | **4,492** | **69,901,545,888** | **0** | | |

"Ratio" means r_out(r*)/r*. The codes are all codes in the Harada–Munemasa database of Hermitian self-dual
codes over GF(4). The database page marks lengths 2 to 20 as "all" codes, and its length-22 file holds the
"723 codes with minimum weight 8". The claim therefore relies on that classification being complete; this was
not checked independently.

**Equivalent codes give equivalent rounds.**
- Coordinate permutations are covered because every output and every pattern is scanned.
- Scaling a coordinate by ω acts as M3^{±1} on that qubit, which fixes T and T⊥ and the output axis.
- Global conjugation (ω ↔ ω²) leaves supports, weights and the letter 1 unchanged, and D'' and L'' below depend only on those.

So the scan covers every code of these lengths, not only the listed representatives.

**Near misses.** Ratios of exactly 1 occur. Examples are the five-qubit round itself (the hexacode, N = 6) and
pass-through rounds of decomposable codes. The largest ratios strictly below 1 are 25/31, 221/239, 1831/1885
and 14837/14999 at N = 8, 12, 16 and 20. Their deficits are 2·3^{k+1}/D_k, where D_k = 31, 239, 1885, 14999
obeys D_k = 8·D_{k−1} − 3^{k+1}. They approach 1 like (3/8)^k without reaching it. This is an observed pattern,
not a proof for larger N. The 723 length-22 codes with d = 8 stay far from the line, at 137/197 or less.

**Relation to earlier work.**
- D. Titov, #270 and #274 (computer-assisted): no postselected stabilizer reduction with at most 11 inputs
  beats √(3/7). The rows here with 13 to 21 inputs lie beyond that bound, but only within this symmetric family.
- Kalra and Prakash searched all [[n,1]] M3 codes with n ≤ 19, with all inputs T. The new parts here are:
  - inputs of both T and T⊥, including n ≡ 3 (mod 6);
  - exact comparisons;
  - the 723 length-22 codes with d = 8.

## Method

Fix a code C, an output j and a pattern K (the set of T⊥ inputs). Scale by P = 7^{N/2}. Every quantity at t*
is then an integer, because all weights in C are even:

- D''(K) = Σ_{c ∈ C, c_j = 0} λ(c) 7^{(N − wt c)/2} (−1)^{|supp c ∩ K|} = P·W_I(t*), proportional to the success probability.
- L''(K) = Σ_{c ∈ C, c_j = 1} λ(c) 7^{(N − wt c)/2} (−1)^{|supp c ∩ K|} = P·W_L(t*)/√7.

By M3 symmetry the output lies on the face axis, and r_out(r*)/r* = 7|L''|/D''. The test is therefore the
integer comparison 7|L''| ≤ D''.

The code enumerates C by a Gray code over its N binary generators. One Walsh–Hadamard transform over the
input support masks then gives all 2^{N−1} patterns at once, in signed 64-bit integers with an asserted
overflow guard (`code/m3exact.py`). D'' > 0 held in every case.

## Verification (rounds R2 and R3)

- **Five-qubit check** (`code/stab.py`). An independent signed-weight-enumerator evaluator for any [[n,1]] code.
  It enumerates the group with exact Pauli phases and finds the logicals by GF(2) elimination. It reproduces
  the five-qubit map t' = (10t³ − 6t⁵)/(1 + 15t⁴) with the checker's orientation (−1, 1, 1).
- **Three-way check** (`code/xcheck_m3.py` → `results/xcheck_m3.txt`). 18 random (code, output, pattern)
  triples are computed by the scan, by exact Choi polynomials (`code/choi.py`), and by the converted [[n,1]]
  code run through `stab.py`. Largest difference 1.1e−15. The X, Y and Z components agree, as M3 symmetry requires.
- **Dense check** (`code/xcheck_dense.py` → `results/xcheck_dense.txt`). An independent state-vector
  computation builds |C⟩ by projection, checks that it is stabilized and M3-invariant, then contracts it with
  the input states. On 14 random cases at N = 12–16 it matches the exact integers to 4.4e−16.
- **Exact replay** (`code/replay_r3.py` → `results/replay_r3.json`). A second exact implementation. Signs come
  from group multiplication, not the weight rule, and pattern sums are explicit ±1 sums, not a Walsh transform.
  It reproduces the full counts for N ≤ 12 (0 beats; ties 32, 204, 1328, 8404, 55632) and matches 1,520 random
  triples at N = 14–20 exactly.
- **Sign check** (`code/signcheck.py` → `results/signcheck.txt`). For every code of every length scanned it checks
  that the generators are independent and commute, and that all 2^N group elements obey Rall's rule. A tampered
  generator sign is detected.

## Heuristic probes outside the family (evidence only, no proof)

- **Graph-state search** (`code/graphsa.py`, `code/sa_run.py`, `code/sa_conn_run.py`). Simulated annealing over
  graph-state Choi tensors with all 8 corners per input. At 13 vertices it found ratio-1 structures or lower
  values; at 10 vertices with connectivity required, at most 0.91. This search is weak and is listed for completeness.
- **Loop networks** (`code/test_net.py`, `code/net_search.py` → `results/heuristics/net_search.jsonl`). Loops of
  five-qubit perfect tensors with random Clifford twists on the internal wires, with all 8 corners per input:
  4-cycle (n = 15), theta graph and K4 minus an edge (n = 13), 5-cycle (n = 19). The best is 0.98778, on the
  5-cycle.
- **Block coordinate ascent** (`code/block_opt.py`, `code/c5_focus.py` → `results/heuristics/c5_focus.jsonl`).
  It optimizes one sign component over all 2^19 input masks exactly at each step. On that 5-cycle it returns the same
  maximum, 0.9877763525, from random starts at every one of the 20 outputs.
- The generic evaluator behind these probes (`code/gen_eval.py`) agrees with the exact Choi polynomials on 15
  random graph states to 1.3e−15 (`code/xcheck_gen.py` → `results/xcheck_gen.txt`).

## Checker

The official `tests/check.py` is gated on Hugging Face (HTTP 401 without a token) and was **not run**.
`submission/protocol.json` is the standard five-qubit control, byte-identical to the one in the #270
materials. `check_output.txt` holds two things:
- our exact re-implementation of the acceptance test (`code/cert.py`): valid at r0 = 6547/10000 with
  orientation (−1, 1, 1) and G(t) = −3t(3t² − 1)(7t² − 1), and it rejects r0 = 0.6546;
- the official verdict on this control as published in the #270 materials, quoted and not re-run:
  `{"valid": true, "level": "A", "milestone": "L1", "score": -0.6547}`.

## Reproduction

Requirements: Python 3.11, NumPy ≥ 2.0 (for `bitwise_count`), Numba 0.6x, SymPy 1.14.

1. Download the database files `data/4H/<L>.magma` (L = 4, …, 20 and `22e`) from
   <https://www.math.is.tohoku.ac.jp/~munemasa/research/codes/hsd4.htm> into `data/munemasa/`. Check them
   against `DATA_SHA256`. They are not redistributed here.
2. For each L and s = 0..3, run `python code/m3exact.py data/munemasa/<L>.magma 4 <s> runs/m3x_<L>_<s>.jsonl`.
   On one core per slice, N ≤ 18 takes under a minute, N = 20 about 33 minutes and N = 22 about 42 minutes.
3. Run `python code/aggregate.py runs results`. It writes `results/summary.json` and `results/per_code_<L>.jsonl`.
4. Run the independent checks with `P6_DB=data/munemasa/`:
   - `python code/replay_r3.py` (writes `replay_r3.json` in the working directory)
   - `python code/xcheck_m3.py`
   - `python code/xcheck_dense.py`
   - `python code/xcheck_gen.py`
   - `python code/signcheck.py data/munemasa/<L>.magma` for each L
5. Run the control: `python code/cert.py submission/protocol.json`.

## Sources (all opened)

- Problem 6 catalog entry: <https://openrsi.foundation/openrsi-physics/data/commons.json>. It is also the only
  source used here for the record (Bravyi and Kitaev, Phys. Rev. A 71, 022316 (2005)); that paper was not opened.
- D. Titov, issue #270 <https://github.com/OpenRSI-Foundation/physics-commons/issues/270>, with materials at
  <https://github.com/DTitovAI/physics-commons-research/tree/edd0decbb312298946f709d4fee82981f8a140d4/problem-6>
  (protocol, check output, proof).
- D. Titov, issue #274 <https://github.com/OpenRSI-Foundation/physics-commons/issues/274>, with materials at
  <https://github.com/DTitovAI/physics-commons-research/tree/c672fd144128786e864eeaa9ac860e1e32c4551d/problem-6-input-memory>.
- A. R. Kalra, S. Prakash, *Invariant Theory, Magic State Distillation, and Bounds on Classical Codes*,
  arXiv:2501.10163v3. Used: §2.4 (n ≡ ±1 mod 6), Theorem 1 (Rall's rule), §3.3 (the exhaustive search) and Appendix B.
- P. Rall, *Signed quantum weight enumerators characterize qubit magic state distillation*, arXiv:1702.06990
  (abstract only).
- M. Zurel, S. Jana, N. de Silva, *High-threshold magic state distillation with quantum quadratic residue codes*,
  arXiv:2603.18560 (abstract only).
- M. Harada, A. Munemasa, *Database of Hermitian Self-Dual Codes over GF(4)*:
  <https://www.math.is.tohoku.ac.jp/~munemasa/research/codes/hsd4.htm>. The classification papers it lists
  were not opened.

## Files

- `submission/protocol.json`: the control.
- `check_output.txt`: the checker section above.
- `code/`: all scripts.
- `results/`: summary, per-code records, cross-check outputs and heuristic runs.
- `DATA_SHA256`: hashes of the database files used.
- `log.md`: the work log.
- `SHA256SUMS`: hashes of every file in this package.
