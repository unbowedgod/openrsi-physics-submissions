# Problem 64 · Bond-energy Griffiths inequality on theta-type graphs for every N

**This is a partial result, not a counterexample.** The frontier task asks for a certified negative covariance, so its all-or-nothing checker would score this submission 0.

## Result

1. **Theorem (every N ≥ 2).** Take a generalized theta graph: two vertices x, y joined by internally disjoint paths. For edges e and f on different paths, Cov(s_e, s_f) ≥ 0 at every J ≥ 0, provided every other path has length at most 2. The two marked paths may have any length. The same holds with e replaced by the terminal pair σ_x·σ_y when every path other than f's has length at most 2. For e and f on the same path it holds with no length condition, but that case is Tomar's Remark 3.1 and is not new.

   Examples are K_{2,m} and K_{2,m} plus the edge xy. For odd N ≥ 5 the different-branch case is new. Tomar proves theta graphs for N = 4, remarks that the proof works for every even N, and covers N = 3 by his no-W4-minor theorem. In K_{2,m} with m ≥ 3 the theorem includes two edges at a common vertex, which Tomar proves only for N = 3, 4, and two disjoint edges that do not form a 2-edge cut.

   **The new ingredient** is that the two-edge path kernel has a closed form for every N:

   ₀F₁(; N/2; (J₁² + J₂² + 2J₁J₂t)/4) = ∏_k (1 + (A + Bt)/j²_{N/2−1,k}).

   By AM–GM all its zeros are real and at most −1. It therefore lies in Tomar's class 𝒦, and his total-positivity framework (Lemma 4.2, (K1), (K2)) gives the sign. Tomar states that framework in a section headed N = 4. Its proofs do not use N = 4, and the proof file explains why it applies at every N.

2. **Corollary.** The same holds when the two observed sides are networks built by series composition and parallel attachment of bundles of edges and two-edge paths, and the rest is one such bundle.

3. **Obstruction (interval-certified).** Take N = 3 and the path x–w–y with couplings 3 and 6, and let t = σ_x·σ_y. Then E[σ_w·σ_y | t] decreases near t = −1: g′(−1) = 6R′(3) − R(3) ∈ [−0.0647558979405750, −0.0647558979405749].

   Conditional bond energies across a two-vertex separator are therefore not monotone in the separator dot product. Proving GKS2 by Chebyshev's inequality through monotone conditional means cannot work in general.

4. **No counterexample in exact screens.** The search tested Abdesselam's coefficientwise CGKS2 inequalities on K₄ (zero couplings allowed), which covers every graph with at most 4 sites within the stated degree ranges. Every coefficient was nonnegative:
   - pair interactions, degrees ≤ 3: n = 3 and n = 5, 292 824 cases each;
   - pair interactions, degrees ≤ 2: n = 3 and n = 4, 10 584 cases each;
   - one multi-body interaction row: n = 3 and n = 4, 58 212 cases each.

   At non-integer n the screen finds negative coefficients only for n < 1.

Not proved: theta graphs with an unmarked path of length ≥ 3 at odd N. Numerically, path kernels of length 3 and 4 at N = 3, 5, 8 have only real zeros ≤ −1, which would give that case. Tomar defers the N = 3 version of this to a companion paper in preparation.

[Proof](submission/proof.md) · [Work log](log.md) · [Replay output](check_output.txt)

## Reproduce

Requires Python 3 with mpmath, NumPy and SciPy. The recorded run used Python 3.9 with mpmath 1.3.0, NumPy 2.0.2 and SciPy 1.13.1, about 4 minutes on 2 threads.

```sh
cd submission/code
sh replay.sh        # last line: PASS: all assertions held.
```

`check_output.txt` is the full output of that run. The official checking program is in a gated Hugging Face dataset and returned "access restricted" without a token, so it was not run.

## Sources

- T. S. Tomar, *Positive correlation of bond energies in the O(3) and O(4) models*, v3 (Nov 2026), https://hexagonmath.org/pdf/2611.01234v1 — Lemmas 2.2, 2.4, 4.2, 4.3, Def. 4.4, (K1)–(K2), Remark 3.1, Thms 1.1–1.3, 4.8 and the remark after it.
- A. Abdesselam, arXiv:2207.07603 (Conj. 1.1, CGKS2).
- I. Herbst, arXiv:2209.11850 (zero-coupling case).
- NIST DLMF §10.21(iii), eq. 10.21.15 (Bessel infinite product), https://dlmf.nist.gov/10.21.
- Physics Commons issues #143, #259 and #371 (PC-621 partial results), read for scope.
