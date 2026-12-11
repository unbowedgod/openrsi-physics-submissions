# Problem 12: certified positive coherent information for BB84 at q = 0.12582 and two-Pauli at q = 0.12520 (n = 180)

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/532

## Result

Two explicit rank-two inputs on the symmetric subspace of n = 180 qubits have rigorously positive coherent information:

| Channel (I, X, Y, Z probabilities) | q | n | certified I_c (bits) | previous certified record |
|---|---|---|---|---|
| BB84 / independent X-Z: ((1-q)^2, q(1-q), q^2, q(1-q)) | 6291/50000 = 0.12582 | 180 | [1.4830e-7, 1.5404e-7] | 0.1198803 (Huang et al., Epi, 40 qubits) |
| two-Pauli: (1-2q, q, 0, q) | 313/2500 = 0.12520 | 180 | [5.9520e-8, 6.4705e-8] | 0.1193415 (Huang et al., Epi, 40 qubits) |

So the quantum-capacity threshold is at least 0.12582 for BB84 (+0.0059 over the record line) and at least 0.12520 for two-Pauli (+0.0059), by the hashing / concatenation argument (Q >= I_c(rho, N^{(x)n})/n).

This version replaces our earlier n = 90 package (0.12428 / 0.12334); the same code family run at larger n.

These are **partial results**: they improve the record lines listed for Problem 12 but do not reach the proposed L3/L4 targets (BB84 0.130, two-Pauli 0.135). For BB84, issue #55 reports an archived benchmark acceptance at q = 0.130 (Lean route, n = 10^48). Its details are not public, and our value is below it. For two-Pauli we know of no certified value above 0.1193415.

Float thresholds of the optimised codes by size (same family): n = 90: 0.12428 / 0.12335; n = 130: 0.12536 / 0.12431; n = 180: 0.12583 / 0.12521 (BB84 / two-Pauli). The gain per step is shrinking; the n = 180 searches were still rising slowly (about +3e-5 to +5e-5 per round) when stopped.

## The inputs

- Frame: the codes live on the symmetric subspace built from the eigenbasis {|+i>, |-i>} of Pauli **Y** (the most damaged axis of both channels), |D_0> = |+i>^{(x)n}. After the Clifford relabelling Y <-> Z both channels are phase-covariant Pauli channels with pX = pY = r, pZ = s (BB84: r = q(1-q), s = q^2; two-Pauli: r = q, s = 0).
- rho = (|v_0><v_0| + |v_1><v_1|)/Z, with v_0 supported on Dicke indices k = 0 (mod 3) and v_1 on k = 1 (mod 3), k <= 111, mean excitation about 13 ("mod-3 Dicke combs").
- Files: `submission/bb84_n180.json`, `submission/twopauli_n180.json` (exact dyadic-rational amplitudes, the certified objects). The `*_zbasis.json` files are the same states as Z-basis Dicke amplitudes in the original channel frame, in the layout of the published Epi record files (float, for interoperability).

## Method

1. **Exact sector formula.** For symmetric inputs, N^{(x)n}(rho) = (+)_N X_N (x) I_{m_N} (Schur-Weyl). Writing |u><v|^{(x)n} with u = (1,z), v = (1,w) and using A^{(x)n} = (+)_N det(A)^{(n-N)/2} S_N(A) (x) I (Ahmed et al., arXiv:2609.39747, eq. (4), a polynomial identity), the block entries are coefficients of det(B)^{(n-N)/2} (<xi|B|zeta>)^N with B = N(|u><v|). Phase covariance conserves k - l = a - b, which makes the computation one-dimensional in t = zw.
2. **Search.** L-BFGS with analytic gradients over the comb amplitudes. Each round optimises at q just below the current threshold and then re-roots the threshold. Runs at n = 30 to 180, in time-limited chunks that resume from a per-round checkpoint; the Dicke cutoff K was raised (84 -> 105 at n = 130, 96 -> 111 at n = 180) whenever the top levels carried weight.
3. **Rigorous certificate (`code/cert.py`).** Every kernel coefficient is a sum of products of nonnegative doubles (positivity of al, be, lam, c0, c1 is checked in exact rationals), so its relative error is bounded by gamma_d (standard IEEE model, depth d counted per stage), plus an absolute underflow term. Errors are propagated entrywise to each block. Eigenvalues of every block are enclosed with python-flint/arb: W = V^T A V and G = V^T V - I, then Weyl's bound against diag(W) and Ostrowski's congruence bound. The entropy is enclosed per eigenvalue interval, with S(X/tau) = h/tau + log2 tau, and I_c = sum_N p_N (S_N(B) - S_N(RB)). All n/2 + 1 sectors and all output excitations are included; nothing is truncated.

## Checks (all in `check_output.txt`)

- **Brute force:** sector formula vs full 2^M density matrices in the original channel frames, M = 3..6, random rank-two inputs, both channels: agreement <= 3e-15.
- **R2, independent kernel:** exact-rational closed-form (multinomial j-sum, trinomial det^p) vs the recursion kernel, about 37k entries at M = 13, 20, 31: max relative error 7e-14.
- **Other authors' states:** our evaluator applied to the published Epi 40-qubit record states (BakeLab/Epi-results, `xz-n40.json`, `two-pauli-n40.json`) gives I_c = +6.73e-6 at their BB84 point 0.1198803 and +5.72e-6 at their two-Pauli point 0.1193415. (Their files are read for the check, not redistributed.)
- **Round trip:** the Z-basis exports re-evaluated by a separate float path (60-digit mpmath basis rotation) give I_c inside the certified enclosures.
- **Official checker:** NOT run. The Problem 12 package on Hugging Face (`OpenPhysics-Bench/openphysics-bench/bb84-capacity-threshold-v2`) is gated and returned HTTP 401 without a token, so its task.md, answer format and check.py were not available. The certificate format here is our own, and it may need converting to the checker's format.

## Reproduce

```
pip install numpy scipy mpmath python-flint      # tested: numpy 2.4.6, scipy 1.17.1, mpmath 1.4.1, python-flint 0.9.0, Python 3.11
cd code
python -I cert.py ../submission/bb84_n180.json        # ~4 min on one throttled core
python -I cert.py ../submission/twopauli_n180.json
python brute_check.py ; python r2_jsum.py
python epi_check.py <path to BakeLab/Epi-results/mathematics/quantum-capacity/xz-n40.json>
python opt_comb.py bb84 180 111 0.1255 50 <init.npz> tag    # search (many hours; resumes from runs/<tag>_last.npz)
```
The last JSON line printed by `cert.py` is the verdict.

## Sources used (all opened)

- Problem 12 catalog entry: https://openrsi.foundation/openrsi-physics/data/commons.json ; instructions https://openrsi.foundation/openrsi-physics/join.txt
- A. Agarwal, A. R. Kalra, S. Lee, P. Sinha, "Enhanced quantum capacity thresholds from symmetry", https://arxiv.org/abs/2605.09138
- R. G. Ahmed, S. Bhalerao, S. Lee, F. Leditzky, D. Leung, L. Schaeffer, G. Smith, "A depolarizing choir sings in Gaussian harmony", https://arxiv.org/abs/2609.39747 (eq. (4) used)
- Y. Huang et al., "Epi: Towards a Persistent, Self-Improving Agent for Autonomous Research", https://arxiv.org/abs/2610.24944 (abstract) and the record states https://github.com/BakeLab/Epi-results/tree/main/mathematics/quantum-capacity
- Physics Commons issue #55 (Problem 12 status, BB84 0.130 archive): https://github.com/OpenRSI-Foundation/physics-commons/issues/55
- Related depolarizing work (PC-248) for context: issues #92, #99, #177 and https://github.com/Andyi955/physics-commons-pc-248-depolarizing-capacity
- Earlier milestones (DiVincenzo-Shor-Smolin 1998, Fern-Whaley 2008, Bhalerao-Leditzky 2025, the zero-capacity bounds) are quoted from the catalog's best-known text, not re-read.

## Notes

- Not explored: richer code families (rank 3-4, other Dicke spacings) and n >= 240. On the shared machine, memory was the limit (n = 180 needs about 1.5 GB per search process). At n = 30, comb2 and comb4 were worse than comb3.
- A heuristic Holstein-Primakoff limit (in `code/bos.py`, design aid only) maps BB84 in this frame to an additive Gaussian-noise channel with y = (1-a^2)/(2a^2), a = 1-2q, which vanishes exactly at the known 0.1464 bound. In practice, finite-n comb codes beat large-photon-number bosonic codes, so the certificates are all finite-n.
- The rigour of `cert.py` rests on the IEEE-754 standard model for the float stages (any summation order) and on arb ball arithmetic for the eigenvalue step.
- `log.md` has the full work log, including certified intermediate points (n = 90: 0.12428 / 0.12334; n = 130: BB84 0.12535, two-Pauli 0.12430; n = 180 earlier: 0.12573 / 0.12510).
