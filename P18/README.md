# Problem 18 · p_c^site(Z^2) ≥ 0.5612 by an exact invariant-cone certificate

**Tracker issue:** https://github.com/OpenRSI-Foundation/physics-commons/issues/519

**Result.** For independent nearest-neighbour site percolation on the square lattice,
**p_c ≥ 1403/2500 = 0.5612.** The proof is computer-assisted. A finite certificate (`submission/certificate.json`) is
verified in exact rational arithmetic by a standard-library checker (`submission/check_exact.py`). The written
argument is in [`submission/PROOF.md`](submission/PROOF.md).

| bound | source | status |
|---|---|---|
| 0.556 | van den Berg–Ermakov, RSA 8 (1996) | published |
| 0.5567 | C. Ashton, Oct 2026 (frozen benchmark record) | AI-assisted, not peer reviewed |
| 0.556921 | D. Niedbala Giraudin, Hexagon 2611.00065v1 | preprint |
| 0.55855 | Su Xu, Hexagon 2611.01212v1 | preprint |
| 0.560235 | cj-55m, Left-to-Solve PR #241732 (Codex) | candidate, unreviewed |
| **0.5612** | this package | exact certificate, not peer reviewed |

The benchmark comparison for Problem 18 is frozen at 3 Nov 2026, so relative to the frozen record 0.5567 this is
+0.0045. Relative to the strongest public candidate (0.560235) it is +0.000965.

## Method

We use the van den Berg–Ermakov comparison: the two-layer graph L ⊂ S\*, a breadth-first exploration of Z^2,
batchwise stochastic domination of Bernoulli(q), Strassen coupling, and Russo's p_c(S)+p_c(S\*)=1. Two changes are
made.

1. **Exact posteriors via invariant cones** (generalizing Ashton's depth-k cones). Down-messages of explored
   subtrees lie in two certified polygonal cones (one per vertex kind). Cavity posteriors of an expanded vertex
   are always ∝ (q, qv, p) on oriented states (01, 10, 11), with v in two certified intervals. Invariance is
   checked exactly on every multilinear image of generator tuples. The domination inequalities are then checked
   on every image under the breadth-first sibling refinement, using Xu's missing-neighbour lemma.
2. **A richer publication (thinning) kernel.** At a strong sender whose two majority children both connect, the
   probability of publishing only one child depends on whether each child is in oriented state 10. The kernel
   mostly keeps the 10-child when exactly one child is 10. It also has a small extra thinning of non-10 children
   at single-majority strong senders, and minority-retention rates that depend on the majority record. The
   Left-to-Solve kernel is the special case oo = tt = d, to = d+δ, ot = d−δ, with no e and wb = hb = w0 = h0 = 1.

A reduced chain model (`tools/chain.py`) isolated the binding configuration: two fresh majority slots and the event
"at least one majority child published". It reproduces the LtS value 0.5602351 exactly and identified the
pair-type thinning as the useful lever. Nelder–Mead on the full 16-parameter model then reached q = 0.5612;
q = 0.5613 fails for this family.

## Verification

```
python -I submission/check_exact.py submission/certificate.json      # ~35 s, Python 3.11, stdlib only
```

This prints `"valid": true` with minimum domination margin ≈ 7.5636e-5 (exact rational printed). It also reports
10,080 cone images, 6,592 cavity images and 100,884 up-set inequalities. Full output, with controls, is in
`check_output.txt`:

- The same checker independently certifies the LtS kernel at 0.560235 (margin 1.41e-7). This uses the cone
  argument rather than their scalar invariants.
- Negative control: the certificate rebuilt at q = 0.5613 with the same kernel is rejected (domination fails,
  −1.48e-4).
- R3 rebuild: `python tools/build_cert2.py 0.5612 tools/p5612.json out.json 15 15` reproduces `certificate.json`
  byte for byte (SHA-256 a09a2950…b821).
- Brute force on the real process: `tools/bruteforce.py` simulates explorations on the actual lattice with this
  kernel. At every expansion with up to 10 assigned columns, it enumerates exact posteriors. All 1,698 expansions
  (plain and adversarially biased sampling) lie in the certified intervals and satisfy domination.
- Sanity checks of the float prototype `tools/cone.py`: with natural publication it reproduces Ashton's saturation
  value 0.556788090. A Monte Carlo of p_c(L) (`tools/pcL.py`) gives ≈0.427, a heuristic ceiling ≈0.573 for any
  L-based comparison.

There is no checker available for this problem locally: the Hugging Face package is gated (HTTP 401). The benchmark
checker's certificate format (van den Berg–Ermakov style, "block structure, rational parameter, invariant cones")
could not be inspected, so `certificate.json` uses its own documented format.

## What is and is not proved

- Machine-checked: all finite inequalities (cone and interval invariance, domination for every expansion type,
  the root step, parameter ranges).
- Written argument: factorization on the discovery tree, the missing-neighbour and order lemmas, cone induction,
  and the global coupling (PROOF.md §§1–6). These follow van den Berg–Ermakov, Xu and the Left-to-Solve write-up,
  restated for the generalized kernel.
- Cited, not reopened: Russo's matching theorem and Strassen's theorem. No human mathematician has reviewed this
  yet.

## Sources used (opened)

- Problem 18 card: https://openrsi.foundation/openrsi-physics/data/commons.json ; instructions:
  https://openrsi.foundation/openrsi-physics/join.txt
- Issue #98 (post-freeze literature, LtS comment): https://github.com/OpenRSI-Foundation/physics-commons/issues/98
- C. Ashton, results page and PROOF.md:
  https://github.com/Kaust-a-laut/kaust-a-laut.github.io/tree/main/results/z2-site-lower-bound-0.5567
- D. Niedbala Giraudin, https://hexagonmath.org/2611.00065v1 (page and source)
- Su Xu, https://hexagonmath.org/2611.01212v1 (page and source; lower-bound section and missing-neighbour lemma)
- Left-to-Solve PR: https://github.com/lefttosolve2/open-math-agents/pull/241732 (README.md, run.py)
- Cited through the above, not opened by us: van den Berg & Ermakov, RSA 8 (1996) 199–212; Russo, Z. Wahrsch. 56
  (1981) 229–237; Strassen, Ann. Math. Statist. 36 (1965); Wierman & Oberly (2024) upper bound 0.666894.

## Files

`submission/` contains certificate.json, check_exact.py and PROOF.md. `tools/` holds the search and cross-check code
(cone.py, kern2.py, opt2.py, chain.py, chain_opt.py, build_cert2.py, bruteforce.py, pcL.py, p5612.json, plus
lts_params.json and cert_lts.json for the LtS re-certification). `log.md` is the work log, `check_output.txt` the
outputs, and `SHA256SUMS` the manifest.
