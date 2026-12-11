# PC-4385 hostile referee report 2 (R6): Lemma 2.4 and the 45 coefficients

_Package copy. Line numbers refer to the package as reviewed, before the fixes it asked for. `work/PC-4385/` and `referee2/` are the authors' working folders and are not in the package: `lemma_indep.py` and `grass_sym.py` are merged into `submission/lemma_check_symbolic.py`, and `redteam_referee.md` is `referee_report.md`._

Date: 2026-12-11 (ET). Reviewer: Claude (Opus 5.5) as adversarial referee. The package
(`submissions/PC-4385/`) was not modified: `sha256sum -c SHA256SUMS` was OK for all 20 files before and after.
Nothing was posted. No Codex or GPT was used. Each check ran as one single-threaded Python process, well
under the 2-core / 1.5 GB limit; no process had to be stopped.

My scripts and their outputs are in `work/PC-4385/referee2/`. They use their own code and do not import the
package. They ran with the work venv (Python 3.11.15, sympy 1.14.0), using `python -I`.

## Verdict: SOUND. The R4 gap is closed.

Lemma 2.4 (proof.md:90-142) closes all three parts of the gap R4 found (redteam_referee.md, Sec. 4):
- (a) regularity where several dependent channels vanish together;
- (b) supersymmetry and R-invariance of the non-planar subtractions 134, 135 and 146;
- (c) whether the continuation is admissible.

Every step of its proof is valid under the package's stated assumptions. I found no step that fails. The
remaining issues are about presentation and honesty (Sec. 5), and none of them changes the result.

## 1. What the gap was (redteam_referee.md, Sec. 4)

The 2610.02124 regular-remainder lemma (draft.tex:545) was applied colour by colour without proof. R4 asked for
three things:
- (a) B_c is bounded or regular at a locus point where 3-4 dependent s_T vanish;
- (b) R U_T = U_T, and supersymmetry, for T = 134 and 146;
- (c) boundedness is sufficient.

## 2. Lemma 2.4, step by step

### Is the statement strong enough for how it is used?

Yes. The Theorem (proof.md:26-28) needs (M) and (T) as identities in (x1,x2,x3), order by order.
- Lemma (iii) gives sum_T K_T [A4 A4]_c|coll = 0 for every safe c at a generic locus point P.
- Sec. 2.3 supplies the channel content (checked by hand by R4).
- The map (xi3,xi5,xi6) -> (x1,x2,x3) has a nonzero Jacobian (2610.02124 draft.tex eq. chart-ranks).
- So a Zariski-open set of P covers an open set of x. A polynomial identity at each order then follows,
  exactly as in 2610.02124 Sec. 2.4.

### (i) Regularity, proof.md:101-121: valid

- **Locality.** A_c = N/(Q prod s_T) with Q(P) != 0. This needs three facts:
  - simple poles;
  - no pole outside the physical channels of c;
  - for a safe c, no s36, <36> or [36] singularity.

  A gluon pole at s36 needs f^{a3a6x}, which makes 3 and 6 adjacent in one trace. A gravity-multiplet pole needs
  delta^{a3a6}, which is a tr(36) factor. 3|3 graviton exchange lands only in tr(T^3)tr(T^3), because
  d^{abc} = 0 for SO(N). I re-derived each of these. At tree level no diagram has two of the six T as
  propagators: they overlap pairwise without nesting. So simple poles in the s_T is natural.
- **Factorization on each divisor.** The residue formula -Delta_6 U_T A_L A_R holds for an arbitrary triple
  (2610.02124 draft.tex:347-381, "T=(abc) represents an arbitrary 3-tuple"). It needs <bc>, [bc] != 0. Every T
  separates 3 from 6, so this holds at P.
- **Density, primality, divisibility.** M vanishes on a dense subset of each divisor germ, so it vanishes on all
  of it. Each s_T is in m \ m^2, so it is prime in the regular local ring. Pairwise independent gradients mean
  the s_T are pairwise non-associate, and in a UFD the product of pairwise non-associate primes divides M.
  All correct.
- **This is not a new argument.** It is the argument 2610.02124 already sketches for its six gravity channels
  (draft.tex:1871-1874: "each is a distinct nonassociate irreducible factor in the local analytic ring"). It is
  applied here to safe colour structures, where s36 is absent. That is why the conclusion is regularity, not
  just boundedness.
- **Geometry, checked symbolically on the whole locus** (`referee2/lemma_indep.py`). This is stronger than the
  package's four sampled points.
  - The chart conserves momentum identically.
  - All six s_T vanish identically on the locus.
  - The 2x2 minors of every pair of gradients are nonzero as rational functions of (xi3,xi5,xi6), so the
    gradients are pairwise independent at generic P.
  - The generic rank of the six gradients is 5.
  - The only two-particle invariant that vanishes identically is s36, and the only three-particle ones are the
    six T.
  - Each s_T is irreducible in Q[xi].
- **Factoring out Delta_6** (proof.md:119-121) cites 2610.02124 App. local-regularity (draft.tex:1876-1883), which
  is colour-blind. Correct.

### (ii) Supersymmetry and R-invariance, proof.md:123-132: valid

- Q-bar Gamma-hat_T = [ab] lt_c + [bc] lt_a + [ca] lt_b = 0 is the Schouten identity, for any triple, planar or
  not.
- Delta_6 kills Q and Q-hat. Q-bar Delta_6 is proportional to the total momentum, which is zero.
- R maps Gamma-hat^1 to -Gamma-hat^1 and swaps Gamma_1' with Gamma_2'. That gives (-1)(-1) = +1 on U_T,
  matching 2610.02124 draft.tex:557-559.
- I checked R U_T = U_T and both annihilations **symbolically**, with generic symbolic spinors, for all six T
  (`referee2/grass_sym.py`: PASS, 81 monomials each).
- The continuation argument (proof.md:130-132) matches 2610.02124 draft.tex:572-574.

### (iii) Projection, proof.md:134-138: valid

- PP(R_{T,c}/s_T) = (PP(U_T)/s_T) times a bosonic colour factor, and PP(U_T)/s_T is a chart polynomial.
- PP(B_c)|_P = 0 follows from the regular-projection lemma (draft.tex:545), which needs a regular,
  supersymmetric, R-invariant selected-sector function. That is exactly (i) plus (ii).
- I recomputed PP(U_T) with my own implementation of the closed-form projection identity (draft.tex:428-431),
  not the package's `coef3`. I then checked s_T | PP(U_T) in two ways for all six T:
  - grevlex reduction with remainder 0;
  - substituting the root of s_T, which is linear in one chart coordinate, gives PP = 0 identically.

### Hidden assumptions

None beyond what the package states. The lemma uses:
- locality of each colour coefficient, with simple poles;
- tree-level factorization through the N=4 vector multiplet in every 3|3 channel, including non-planar ones;
- a massless spectrum of only the N=4 vector and N=4 gravity multiplets;
- generic-N trace independence (proof.md:224);
- R on the full amplitude;
- PP(A_c) = 0 for each safe c.

The first three are the "locality and tree-level factorization" of the 2610.12318 setup. The last three are
listed in proof.md Sec. 5. The spectrum assumption is used implicitly at proof.md:106-108 and deserves one
explicit sentence; 2610.02124 states its analogue at draft.tex:167 and 1083.

### Does lemma_check.py verify what the lemma claims, and does it pass?

It **passes on rerun**: LEMMA CHECKS PASS, 24 s, run from a scratch copy of `submission/code`. The output is
identical to `out_lemma_check.txt` apart from CRLF line endings (`referee2/out_lemma_check_rerun.txt`).
- All arithmetic is exact, with sympy rationals and polynomials. **No floats anywhere.**
- Part (3) (lemma_check.py:107-114) is fully symbolic. It is exact multivariate division by one polynomial,
  which is a Groebner basis of its own ideal, so remainder 0 proves divisibility.
- Part (1) (lemma_check.py:25-48) evaluates at **4 sampled exact rational locus points**.
  - Logically, one exact witness point is enough for "generic P". The locus is irreducible and rationally
    parameterised, so a polynomial minor that is nonzero at one point is nonzero on a dense open set.
  - Neither the script nor proof.md:117-118 states this reasoning.
  - My symbolic check above closes it.
- Part (2) (lemma_check.py:92-105) evaluates at **one random exact rational spinor configuration**.
  - For a polynomial identity, that is a probabilistic witness, not a proof.
  - The identities are trivial: Schouten, plus the structure of R.
  - My symbolic check above closes it.

## 3. The published coefficients

- **Source confirmed.** arXiv:2610.12318 v1, "Cornering the Heterotic String" by Chiang, Huang and Weng
  (abs page opened; citation_date 2026/10/08). The TeX source is `work/PC-4385/src/b/Draft3.tex`, with matching
  title and authors. The coefficients are in Sec. 4.1 "Two solution branches", heterotic branch:
  - eq:SUSY_akq (Draft3.tex:469-480);
  - eq:SUSY_bkq (Draft3.tex:482-500).
- **Count.** The tables print 20 a-entries (a_{k,q}, k <= 7, q <= k/2) and 20 b-entries (b_{k,q}, k <= 8).
  - The package's "45" adds the 5 free seeds b00, b22, b44, b66 and b88 (orders.py:23).
  - The seeds match by construction: orders.py sets them and family_vs_paper.py takes them as inputs.
  - So **40 entries are a non-trivial match**, not 45. See issue 1 in Sec. 5.
- **Independent recomputation** (`referee2/coef_indep.py`). My method differs from family_vs_paper.py: I scale
  (s,t) -> (Ls,Lt), take sympy series in L, and transcribed the tables by hand from Draft3.tex. Results:
  - **all 40 non-trivial entries match** (for example a_{7,2}, a_{7,3}, b_{8,0}, b_{8,2}, b_{8,4}, b_{8,6},
    b_{7,0}, b_{6,0}, b_{5,2}, b_{4,0});
  - cyclicity a_{k,q} = a_{k,k-q} holds;
  - all odd-q b vanish;
  - the 5 seeds return themselves.
- **Heterotic sanity check.** With b00 = alpha', b22 = zeta3 alpha'^3/2 and b44 = zeta5 alpha'^5/8, my
  expansion gives the following, matching eq:heterotic_coefficients (Draft3.tex:255-261):
  - b10 = -alpha'^2;
  - b20 = alpha'^3(1 - zeta3/2);
  - b32 = -zeta3 alpha'^4/2;
  - a10 = 2 zeta3 alpha'^3;
  - a31 = 4 zeta5 alpha'^5;
  - a41 = -2 zeta3^2 alpha'^6.

## 4. Is "full solution under stated assumptions" honest?

- **The task** (catalog commons_founding.json, entry "PC-004385", opened 2026-12-11) asks to "Derive the exact
  closed-form all-order nonlinear functional master identity in the mixed- and triple-trace sectors that
  generates these coupled Wilson-coefficient relations and proves the common exponential form to all orders."
  It names "a discrete R-symmetry projection and six-point scalar parity on a special collinear locus" as the
  method that works in the pure theories. Status: open; verification: expert.
- **Do the assumptions match the task?** Yes. The package uses:
  - the 2610.12318 setup;
  - the discrete R of 2610.02124;
  - the 2610.02124 component form of scalar ("peculiar") parity on each safe mixed and triple colour structure.

  2610.12318 itself names exactly this route as the open next step (Draft3.tex:953): "ref. [Huang:2026ghg]
  derives gauge and gravity master equations using scalar parity and a discrete R-symmetry ... Extending these
  methods to the mixed- and triple-trace sectors could establish the common exponential form factor and
  rational double-trace prefactor to all orders."
- **Parity is stronger than 2610.12318's literal version, and the package says so.** 2610.12318 restricts
  contact terms to parity-even Mandelstam polynomials in its pole decomposition (Draft3.tex:425, 437), for
  chosen components. The package's per-structure component equality is stronger, and proof.md:209-211 says so.
  It does not presuppose the exponential form: the heterotic string satisfies it (R4).
- **The claim is not weakened to a known result.** 2610.02124 covers only pure SYM and pure SUGRA. 2610.12318
  reaches only a_{7,q} and b_{8,q}, with the single-trace relations of Elvang et al. added (Draft3.tex:463).
  I did not redo R4's literature search (INSPIRE, 2026-12-10).
- **The scope is stated honestly:**
  - necessity only;
  - the gravitational branch only;
  - not the type-I branch, the tr(T^3)^2 sector, or U(N).

  The type-I branch is not needed for the task's "common exponential form", which is a heterotic-branch
  statement. kappa^2 a00 = 0 holds on both branches: trivially at kappa = 0, and from the Theorem at kappa != 0.

## 5. Issues, most serious first (none changes the verdict)

1. **"45 printed coefficients" overstates what was verified.** README.md:37, issue_draft.md:17 and proof.md:199
   say 45, but 5 of the 45 are the free seeds, which match by construction. Write "all 40 printed relations
   (20 a_{k,q}, 20 b_{k,q}) in terms of the 5 seeds".
2. **The genericity reasoning for sampled points is missing.** proof.md:117-118 and lemma_check.py:30-48 do not
   say why sampled exact points prove the generic statement. Add one sentence (the irreducible rational locus
   with a nonzero minor at a witness point), or make part (1) symbolic, as in `referee2/lemma_indep.py`.
3. **The UFD argument is not attributed.** proof.md:140-142 does not say that the UFD / non-associate-prime step
   is the one sketched in 2610.02124 App. local-regularity (draft.tex:1871-1874). Cite it. The new content is
   applying it colour by colour, plus the observation that s36 is absent for safe c.
4. **The reason given for the chart is the wrong one** (proof.md:101-103). O_P of the affine chart is regular
   trivially. What is needed is that the gauge fixing is nondegenerate at P (<12> = [34] = 1, and the first
   components of lambda_3..6 equal 1), so that the chart is a local section near P. The rank-2 spinor matrices
   matter for factoring out Delta_6, not for this.
5. **lemma_check.py part (2) checks one random point** (lemma_check.py:92-105). The polynomial identities it
   tests are checked at a single random point. The analytic argument is complete, and my symbolic check passes.
   Optional: make part (2) symbolic.
6. **The spectrum assumption is implicit** (proof.md:106-108): only the N=4 vector and gravity multiplets are
   exchanged. State it explicitly.

## Sources opened

- arXiv:2610.02124, https://arxiv.org/abs/2610.02124 (abs page). TeX source at work/PC-4385/src/a/draft.tex:
  Sec. 2.1-2.4, Sec. 4.2, App. local-regularity.
- arXiv:2610.12318, https://arxiv.org/abs/2610.12318 (abs page). TeX source at work/PC-4385/src/b/Draft3.tex:
  Sec. 1, 2.2, 3, 4.1-4.2, Conclusions.
- Catalog: https://openrsi.foundation/openrsi-physics/data/commons_founding.json, entry "PC-004385".
- Earlier report: work/PC-4385/redteam_referee.md.
