# PC-4385 hostile referee report (R4, independent)

_Package copy. Line numbers refer to the proof.md draft this referee reviewed, before Lemma 2.4 was added. The referee's scratch scripts (indep.py, uniq.py) are not included._

Date: 2026-12-10. Reviewer: Claude (Opus 5.5) as adversarial referee. The package was not modified. Nothing was posted.
Scratch scripts (indep.py, uniq.py) were run with the package venv (sympy 1.14).

**Verdict: SOUND for the mathematics. One GAP that can be fixed, in how the physics input is presented. It is the
same kind of gap the source paper has.** Steps 1-3 are correct and the equations (M) and (T) follow from the stated
setup. The weakest link is the colour-by-colour transfer of the 2610.02124 regular-remainder lemma. This is an
assumption whose justification is only sketched (proof.md:64-80, 154), and the write-up should present it as one.

## 1. Are (M) and (T) implied by the setup?

- **Channel weights.** K_T for 123/234/345 match 2610.02124 Sec. 2.3. K_T for 134, 135 and 146, namely
  (eps/2)(x1+x3, x1+x2, -(x1+x3)), match 2610.02124 App. C (draft.tex:2084-2089): these are the one-flavour-group
  quotients, which are exactly the N=4 SYM-half quantity that EYM needs. Correct.
- **Normalisation.** 2610.12318 Sec. 2.2 (eq. single_double_tr) uses the fully Bose-symmetric prefactor
  delta^8(Q)[34]^2/<12>^2. This is the same one-group prefactor the 2610.02124 gravity section uses. So "K_T times the
  colour-projected product of reduced functions" is the right combination. The tr(123456) structure reproduces the
  boxed SYM master equation, a nontrivial check of the overall sign and channel conventions.
- **Colour algebra.** The SO(N) completeness relation is copied correctly, and tr(X T)tr(T Y) = 1/2[tr XY - (-1)^|Y| tr XY^R]
  is right. Exchange in a 3|3 channel:
  - Graviton-multiplet exchange needs a (ggg + gravity-state) four-point amplitude. That amplitude carries colour
    f^{abc} (d^{abc} = 0 for SO(N)), so it lands only in tr(T^3)tr(T^3). The claim is correct.
  - Hence only gluon exchange feeds the mixed and triple-trace sectors, and its normalisation is the same in every
    channel.
- **Channel content, checked by hand.**
  - tr(14)tr(23)tr(56): exactly channels 123, 234, 134 and 146 admit a double-trace times double-trace split, and
    345 and 135 do not. The 134 and 146 terms combine into (x1+x3)[F(x3,x1) - F(x1,x3)]F(x1+x3,x2), because
    F^DT(x1+x3,x4) = F^DT(x1+x3,x2).
  - tr(23)tr(1465): channels 123, 234 and 146, using F^DT(x1,x4) = F^DT(x1,x2+x3). These match (M).
- **Safety (the s36 pole).**
  - A gluon pole at s36 needs f^{a3a6x}, which makes 3 and 6 adjacent in one trace.
  - A gravity-multiplet pole needs delta^{a3a6}, which is a tr(36) factor.
  - (M) and (T) put 3 and 6 in different traces, so neither pole appears. Correct.
- **Independent check of (M) on the seed.** By hand, (M) holds for F^ST = -g^2/(ac) and
  F^DT = -k^2/(s(1+bs)) for any b. The cubic exponents also match: both sides give a^3 + c^3 + s^3 - (s+a+c)^3.
  (T) with D = h reduces to (x1-x3)g(x1+x3) = x1 g(x1) - x3 g(x3), where g = 1/h. Its only solution with g(0) = 1
  is g = 1 + bx.

## 2. The mathematics of the proof

- **Step 1 (exponential).** Verified line by line:
  - Dividing by h(s) is legitimate, since h(0) = 1 and h is a formal series.
  - d/ds at s=0 uses symmetry of S correctly.
  - tau is even: d/ds of T(s,-s-t) at s=0 gives tau(t) = tau(-t), using T(0,.) = 1.
  - The Euler operator is invertible on series with zero constant term, and log S(0,0) = 0.
  - Odd q and q=0 drop out. The power-sum rewriting was checked symbolically.
- **Step 2 (additivity).** The cocycle identities were checked by hand. Additivity of a formal series kills every
  coefficient of t^{n+1} with n >= 1. This is done coefficient by coefficient in s, so it needs no analyticity and
  no regularity assumption. R(s,0) = T(s,0)/S(s,0) = 1. No hidden assumption.
- **Step 3 (Riccati).** Re-derived by hand: the x2 = 0 specialisation is correct, and its O(x3) term gives
  -x1 h' = h(1-h).
  - With h(0) = 1, the recursion (k-1)h_k = sum h_j h_{k-j} leaves only h_1 free and forces h_k = h_1^k.
    A sympy solve (indep.py) gives h2 = h1^2, h3 = h1^3, h4 = h1^4, so h = 1/(1+b00 s).
  - h = 0 is excluded by the normalisation D(0,t) = 1, which fixes the graviton pole -kappa^2/s. That exclusion
    is legitimate. h = 1 is the b00 = 0 member, and an "integration constant" is exactly b00.
  - The analytic solutions h = 1/(1+Cs) are all members. Others, like h = 1/(1-C/s), are not formal series at 0.
  - The x2 = 0 specialisation is allowed because each order is a polynomial identity (the same remark as
    2610.02124 draft.tex:608).
- **Branch conditions.** g != 0 and kappa != 0 are needed only to normalise S and D. Cyclicity of S and the
  D(s,t) = D(s,u) symmetry are part of the setup. kappa^2 a00 = 0 follows, because log S has no degree-2 term.

## 3. Independent recomputation

- **Closed form against the printed tables.** indep.py expands the closed form and compares it with the
  2610.12318 tables eq:SUSY_akq and eq:SUSY_bkq. All of these match exactly:
  - a: a00, a10, a20, a41, a63, a72, a73
  - b: b10, b22, b32, b64, b80, b86, b88
- **Uniqueness.** uniq.py is my own implementation, sharing no code with the package. It solves generic truncated
  series of (M)+(T) order by order through degree 7. Free parameters appear only at degrees 1, 3, 5 and 7
  (b00, b22, b44, b66). It also reproduces a10 = 4 b22, b20 = b00^3 - b22 and b42 = b00^2 b22 + 2 b44, as in the
  paper. This agrees with the package's mod-p kernel count.

## 4. Assumptions: are they smuggled in?

- **Scalar parity on every mixed and triple-trace structure (proof.md:152).**
  - The parity relation (2610.02124 eq. parity-assumption) relates two flavour components on the same legs, so it
    acts within each colour coefficient. A theory with peculiar parity (spacetime parity plus R-conjugation, given
    CP) has it for all structures. The heterotic string is a member of the family and satisfies every safe
    equation.
  - It is stronger than what 2610.12318 literally imposes: a parity-even contact-term restriction on chosen
    components. But the PC-4385 statement itself names "a discrete R-symmetry projection and six-point scalar
    parity" as the tools. So this is acceptable if it is stated clearly. It is stated.
  - It does not presuppose the exponential form.
- **Discrete R.** This is the SU(4) element R of 2610.02124 (draft.tex:515-529). SU(4)_R is a symmetry of the N=4
  EYM tree amplitudes, so the assumption is benign.
- **GAP: remainder-lemma transfer (proof.md:64-80 and 154).** The package asserts, and does not prove, three things:
  - (a) Each colour coefficient's subtracted remainder is regular, or bounded, at the coincident locus, where 3
    or 4 dependent channel coordinates vanish together. 2610.02124 itself only sketches this for gravity
    (draft.tex:1246-1252: "bounded along a nonsingular approach").
  - (b) The pole subtractions for the non-planar channels 134/146 are supersymmetric and R-invariant. 2610.02124
    shows R U_T = U_T explicitly only for the planar channels (draft.tex:558). For the other channels it relies on
    the gravity section.
  - (c) Continuations of F^DT regular near the locus are admissible. This holds, because the first arguments x1,
    x3 and x1+x3 are nonzero.

  The indirect evidence is strong:
  - an independent recomputation of K_T;
  - the heterotic seed passes every safe structure and fails every unsafe one;
  - an exact match of all 45 coefficients, which were obtained independently by 2610.12318 from the full Ward
    identities. If (M) or (T) were too strong, this match would already fail through order 8.

  But a referee would ask for a short lemma: "for safe c, the coefficient of c in the remainder is supersymmetric,
  R-invariant and bounded on the locus approach, so PP vanishes on it". In particular:
  - check R U_T = U_T for T = 134 and 146;
  - say that boundedness is enough, as in 2610.02124 gravity.

  Fix: add that paragraph, or move the transfer into the explicit-assumption list as a named hypothesis. Partly
  done already at proof.md:154. The fix does not change the result.
- **Minor.**
  - The theorem says "every formal solution of (M) and (T)". The physics claim also needs (M) and (T) to hold,
    which is exactly the gap above. Worth one sentence.
  - The Converse (generic-N trace independence) is fine.
  - Existence of a six-point completion is correctly disclaimed.

## 5. Novelty

- 2610.12318 (Chiang, Huang, Weng) says explicitly, at Draft3.tex:459 and 953, that it only expects the result to
  hold to all orders. It names extending 2610.02124 to the mixed and triple-trace sectors as future work.
- INSPIRE lists 4 citing records as of 2026-12-10: 2610.27084, 2611.14595, 2610.31665 and 2610.40764. None proves
  the all-orders EYM form. 2610.27084 is a positivity/extremality study of Veneziano.
- An arXiv/web search found no later all-orders proof.
- The method is a direct extension of 2610.02124, so the novelty is in carrying it out. The finding that the mixed
  sector alone fixes S, without the single-trace relations 2610.12318 needed, is new.

Sources: https://arxiv.org/abs/2610.12318, https://arxiv.org/abs/2610.02124, https://inspirehep.net/literature/3212983
