# PC-5395: none of the five scoped extreme rays of the five-variable Shannon cone is entropic

> **Status.** Issue [#504](https://github.com/OpenRSI-Foundation/physics-commons/issues/504) (posted 11 December 2026) already reports that none of the five registered rays has a finite entropy realization. This package was found independently, by a different method, and is offered as supporting evidence for #504; it claims no priority. What it adds is the exact integer certificate method with a standard-library verifier, the five-variable conditional inequality below, and the note that ray 874 is not even almost entropic.

**Problem.** [PC-5395](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5395) asks which faces F of the five-variable Shannon cone Γ₅ have an entropic vector in their relative interior. Its checker milestone asks for rational finite joint laws that realize the exact relative-interior patterns of the tight extreme rays **333, 419, 612, 874 and 1313** in the Boege–Bolt–Studený (BBS) supplementary catalogue.

**Result (negative, exact).** No such joint law exists, for any of the five rays. For each ray h, no positive multiple c·h is the entropy vector of five jointly distributed finite-valued random variables. A face that is a ray has the open ray as its relative interior, so none of these five faces contains an entropic vector there. The checker milestone cannot be met as stated.

Each proof is an exact integer certificate. It combines Studený's double-Markov lemma ([arXiv:2012.04092](https://arxiv.org/abs/2012.04092), Lemma 8) with an LP infeasibility (Farkas) certificate over Shannon inequalities. A standalone verifier (`submission/replay.py`, standard library only) checks every certificate.

**Consequence.** BBS ([arXiv:2402.14053](https://arxiv.org/abs/2402.14053), §7.6 and §8 remarks (2)–(3)) leave 16 of the 1319 permutation types of tight extreme rays undecided. Eleven of them violate a probabilistic CI rule. The five scoped rays are the remaining types. The same method also certifies the eleven, independently of BBS's rule computation. Combined with BBS, every tight extreme ray of Γ₅ that is not linearly representable (among the 154 self-adhesive types) is now certified non-entropic. So, by BBS's classification, the extreme rays of Γ₅ with an entropic relative interior are exactly the linearly representable ones: 138 tight types, plus the modular rays. This settles the *entropic* half of Csirmaz's Problem 2 ([arXiv:2509.12439](https://arxiv.org/abs/2509.12439), §9.5). Whether these 16 types are **almost** entropic remains open, apart from the 5 of the 11 that BBS exclude and ray 874 (see below). The conditional inequalities used here need not hold for limits of entropic vectors.

## The rays (catalogue order: nonempty subsets of {1,…,5}, by size, then lexicographically)

| ray | h(1..5) | pairs 12 13 14 15 23 24 25 34 35 45 | triples 123 … 345 | quads | h(N) |
|---|---|---|---|---|---|
| 333 | 3 3 2 2 2 | 5 4 4 5 5 5 4 4 4 4 | 6 6 6 5 5 6 5 6 6 5 | 6 6 6 6 6 | 6 |
| 419 | 4 3 3 2 2 | 6 6 6 6 6 5 5 5 5 4 | 8 8 8 8 8 6 7 8 6 6 | 8 8 8 8 8 | 8 |
| 612 | 3 2 2 2 2 | 5 4 4 5 4 4 4 4 4 4 | 6 6 5 5 6 6 5 5 5 6 | 6 6 6 6 6 | 6 |
| 874 | 4 3 3 2 2 | 5 5 5 5 6 4 4 5 5 4 | 6 6 6 6 6 5 6 6 5 5 | 6 6 6 6 6 | 6 |
| 1313 | 3 3 3 3 2 | 5 5 6 5 6 5 5 5 5 5 | 7 7 6 7 6 6 7 6 7 7 | 7 7 7 7 7 | 7 |

Checked exactly: each vector is a polymatroid, is tight (h(N) = h(N∖i) for all i), and its tight elemental inequalities have rank 30, so it spans an extreme ray. All five satisfy every Ingleton instance on single variables, so the Csirmaz–Csirmaz five-variable inequalities ([arXiv:2512.23316](https://arxiv.org/abs/2512.23316), Lemma 9) cannot cut them. All five also pass the one-step copy lemma at every L ⊆ N (the polymatroid is self-adhesive). Each violates the Dougherty–Freiling–Zeger linear rank inequalities ([arXiv:0910.0284](https://arxiv.org/abs/0910.0284)) (4) and (5); 874 also violates (9), (10) and (15). The proofs therefore use the fact that exact entropy vectors carry more structure than their limits.

## The argument

**Double-Markov lemma** (Studený 2021, Lemma 8; also called double Markovity). Suppose ξ_A ⊥ ξ_B | ξ_C and ξ_A ⊥ ξ_C | ξ_B hold exactly. Then there is a random variable ξ_W that is a function of ξ_B and of ξ_C with ξ_A ⊥ ξ_BC | ξ_W. With a conditioning set D, apply it to (A, BD, CD). The premises become I(A;B|CD) = I(A;C|BD) = 0, and the conclusions become H(W|BD) = H(W|CD) = 0 and I(A;BCD|W) = 0.

Suppose ξ realized c·h. Then every zero of h is an exact conditional independence or functional dependence of ξ, so W exists, and the entropy vector of (ξ, W) is a polymatroid obeying these rows. The certificate shows that no such polymatroid exists.

**A new five-variable conditional inequality.** For rays 333, 419, 612 and 874 all four certificates reduce to one inequality, up to relabeling (e is the fifth variable):

> If X_a ⊥ X_b | X_c X_d and X_a ⊥ X_c X_d | X_b, then **I(a;bcd) + I(a;c|e) ≤ I(a;cde) + I(b;c|e)**.

*Proof.* Take W from the lemma: W is a function of X_b and of X_cX_d, and X_a ⊥ X_bcd | W. Then

0 ≤ I(e;a|W) + I(b;c|eW) + I(c;W|ea) + I(d;a|ecW) = H(a) − I(a;bcd) + H(eb) − H(ea) − H(ebc) + H(ecd) + H(eca) − H(ecda).

The identity follows by expanding the four terms with H(S∪W) = H(S) whenever S ⊇ b or S ⊇ cd. Then H(aW) − H(W) = H(a) − I(a;W) = H(a) − I(a;bcd), using the Markov property. The right-hand side equals I(a;cde) + I(b;c|e) − I(a;c|e) − I(a;bcd). ∎

| ray | (a,b,c,d,e) | premises | LHS | RHS |
|---|---|---|---|---|
| 333 | (5,2,3,4,1) | I(5;2\|34) = I(5;34\|2) = 0 | 2 | 1 |
| 419 | (2,1,4,5,3) | I(2;1\|45) = I(2;45\|1) = 0 | 2 | 1 |
| 612 | (3,1,2,5,4) | I(3;1\|25) = I(3;25\|1) = 0 | 2 | 1 |
| 874 | (2,1,5,4,3) | I(2;1\|45) = I(2;45\|1) = 0 | 4 | 3 |

**Ray 874 already follows from published results** (found in our red-team review). With X=X2, Y=X3, Z=X1, U=X4X5 (a merged variable), the premises of Studený's [3cI] (arXiv:2012.04092, Theorem 1), I(2;1|45) = I(2;45|1) = 0, hold on the ray, while the Ingleton expression (Lemma 4) equals −1. [1cI] (I(2;3) = I(2;3|1) = 0), [2cI] and [5cI] apply as well. Studený notes (end of §4, citing Kaced–Romashchenko) that [3cI] holds for limits of entropy functions. So ray 874 is not even **almost** entropic. BBS left it undecided because their rule check used single variables only. The new content of this submission is therefore rays **333, 419, 612 and 1313**. None of them violates any of [1cI]–[5cI], even with merged or conditioned variables.

**Ray 1313** needs two nested applications of the lemma.
1. The ray has I(1;2|35) = I(1;3|25) = 0. This gives W, a function of X2X5 and of X3X5, with X1 ⊥ X235 | W.
2. Two statements about W are forced, for every polymatroid obeying the rows so far:
   - I(4;5W|2) = I(4;5|2) + I(4;W|25) = 0 + 0.
   - I(4;2|5W) + I(1;2|45W) + I(1;5|W) + I(4;W|15) = h25 − h1245 + (h1 − I(1;235)) + h145 − h15 = 5 − 7 + 1 + 6 − 5 = 0. Each term is nonnegative, so all are 0.

   Since the realization's entropy vector obeys the rows, these are exact zeros of the realization. The lemma then gives V, a function of X2 and of X5W, with X4 ⊥ X25W | V.
3. An exact infeasibility certificate (17 elemental Shannon terms, 13 equality multipliers) finishes the proof. It reduces to: eight nonnegative terms sum to h2 − h23 − h4 + h34 + h35 − h245 − h345 + h2345 + H(4|V), with H(4|V) = h4 − I(4;25) = 2. The total is −1.

## Files

- `submission/certificates.json`: for each of the 5 rays, and for the 11 other BBS-undecided types, the ray vector, the lemma applications, the forced-zero certificates and the final infeasibility certificate. The format is self-describing: Shannon terms are named by their elemental inequality, and equality rows by their meaning (`value`, `function_of`, `markov`).
- `submission/replay.py`: standalone exact verifier (Python standard library, `fractions`). It rebuilds every elemental inequality and checks that each equality row is justified by a lemma application. It checks extremality and tightness, then each identity and right-hand side exactly.
- `submission/cdm_identity.py`: symbolic check, with free entropy symbols, of the identity behind the conditional inequality above.
- `submission/check_numbering.py`: confirms that the vectors carry the BBS catalogue numbers, using `mathematica/doc-vectors-all.nb` from the BBS site.
- `submission/search/`: the search code that found the certificates (HiGHS LPs via SciPy, exact rational post-processing), plus the parsed catalogue (`dl/rays_all.json`, 1319 types; `dl/rays154_ingleton.json`, the 154 self-adhesive types).
- `check_output.txt`: full replay output, numbering check and control runs.
- `log.md`: work log.

## Reproduce

```
cd submission
python3 -I replay.py certificates.json                       # exact verification, < 1 s
curl -sSLO https://cinet.link/data/selfadhe-lattices/mathematica/doc-vectors-all.nb
python3 -I check_numbering.py doc-vectors-all.nb               # catalogue numbering
# optional search re-run (needs numpy, scipy, highspy):
cd search/code && python run_dm.py 333 419 612 874 1313 && python cert.py && python reduce_cert.py && python cert_1313.py
```

## Controls and checks

- No false exclusions: the one-step double-Markov LP was run on every nontrivial double-Markov instance of the 138 linearly representable (hence entropic) types, 8,638 instances; none was infeasible. The two-step search was run on 12 random linear types (seed 5395, up to 12 first steps each): 135,111 instances, none infeasible.
- Lemma 8 was checked on 300 random exact double-Markov distributions with a conditioning set (the connected-component construction): H(W|BD) = H(W|CD) = I(A;BCD|W) = 0 in every case.
- The verifier rejects tampered certificates: a changed multiplier, a perturbed ray, an unjustified functional-dependence row, an altered premise, a truncated premise certificate and a negative multiplier were all rejected.
- The copy-lemma LP correctly excludes non-self-adhesive control rays (catalogue nos. 1, 2, 50 and 100).

## Limits

- The official checker package is gated on Hugging Face and returned HTTP 401 without a token, so it was not run. The milestone asks for realizations, which this submission proves impossible. `replay.py` is the check provided instead.
- These results concern **entropic** vectors, meaning exact finite distributions. Almost-entropicity of 333, 419, 612 and 1313 is not decided. Ray 874 is not almost entropic, by [3cI].
- The "Consequence" paragraph relies on BBS's published classification: 1165 types outside st⋄(5), and 138 types matching DFZ's linear rays. It was not recomputed here, except for the 16 undecided types.
- The literature search covered arXiv queries and the problem's listed sources up to 2026-12-10. Csirmaz–Csirmaz (v2, March 2026) still call some five-variable extreme rays undecided. No source was found that settles these five.

## Sources (all opened)

- T. Boege, J. H. Bolt, M. Studený, *Self-adhesivity in lattices of abstract conditional independence models*, [arXiv:2402.14053v3](https://arxiv.org/abs/2402.14053); supplementary data <https://cinet.link/data/selfadhe-lattices> (files `mathematica/doc-vectors-all.nb`, `mathematica/doc-ingleton.nb`, `linrays5/undecided`).
- M. Studený, *Conditional independence structures over four discrete random variables revisited: conditional Ingleton inequalities*, [arXiv:2012.04092v3](https://arxiv.org/abs/2012.04092) (Theorem 1, Lemma 4, Lemma 8).
- L. Csirmaz, *Exploring the entropic region*, [arXiv:2509.12439](https://arxiv.org/abs/2509.12439) (Table 1, §9.5 Problems 1–2).
- E. P. Csirmaz, L. Csirmaz, *Information inequalities for five random variables*, [arXiv:2512.23316v2](https://arxiv.org/abs/2512.23316).
- R. Dougherty, C. Freiling, K. Zeger, *Linear rank inequalities on five or more variables*, [arXiv:0910.0284](https://arxiv.org/abs/0910.0284).
- Problem sources also scanned: [arXiv:2205.11461](https://arxiv.org/abs/2205.11461), [arXiv:2602.03363](https://arxiv.org/abs/2602.03363), [arXiv:2512.02767](https://arxiv.org/abs/2512.02767), [arXiv:2204.03971](https://arxiv.org/abs/2204.03971), [arXiv:1501.04867](https://arxiv.org/abs/1501.04867).
