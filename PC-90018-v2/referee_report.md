# PC-90018 v2: adversarial referee report (2026-12-10, ET)

_Copied into the package unchanged except for this note. Paths under work/ are the working folder and are not included. README and issue_draft line numbers in section 4 refer to the text before those nits were fixed; cert2.py line numbers are unchanged._

**Verdict: SOUND.** No gap found in the claim beta_c > 1589/2500 (t_c < 2500/1589 = 1.573317), nor in the backup
beta_c > 635/1000. What remains are wording and documentation nits (listed below). None of them affects the result.

Scope and limits. I read the package (submissions/PC-90018-v2, SHA256SUMS still verify), the v1 diff and the
Douglas-Mghirbi appendix and programs (work/PC-90018/ext/bracket-appendix.tex, downloaded from the authors' GitHub). I
did not open the Zenodo PDF itself. I did not reopen the imported refereed theorems (GHS/Lebowitz, ACCN/DGT jump);
they are used exactly as Douglas-Mghirbi state them. I did not rerun the 27M-state trial-vector search. I ran one
independent checked Collatz pass on the existing start vectors, at 2 threads and under 0.6 GB. My scripts are in
work/PC-90018/referee/.

## 1. Mathematics: does the k-tail ("coordinatewise") restatement hold?

Yes. I rederived each step for k tails.

- **GHS comparison (Lemma B.4).** This lemma does not use the structure of G. It needs only that G is translation
  invariant and summable, with 0 <= G <= J, nonnegative couplings and fields along the interpolation, and
  tau >= 2 beta sum_r (J_r - G_r). The discarded remainder J - G >= 0 enters only through the row sum of J - G in
  M_s' <= tau (M_s - u) chi_s, which bounds the third-cumulant (GHS) term. The sign of each coupling matters only through
  a_i > 0 (asserted, cert2.py:40). So the method of the paper is unchanged: a lower kernel plus a compensating field
  gives m_J(beta) <= u, and then the jump excludes order. The direction is right: m(beta) = 0 gives beta <= beta_c,
  hence t_c <= 1/beta, and strictness follows from continuity in beta at fixed q_i, a_i and vectors, as in the paper.
  No FKG or Griffiths hypothesis is needed for each tail separately.
- **Transfer representation.** The tail field is sum_i b_i e (2 y_i - 1), which is linear in each history coordinate.
  The coordinates update independently, y_i' = q_i y_i + (1 - q_i) d, and the gauge prod_i exp(2 b_i y_i/(1 - q_i))
  factorizes. I rechecked the algebra (e = + gives 4 b_i y_i - b_i - 2 b_i d; e = - gives b_i - 2 b_i d). The
  operator is a Kronecker product of k one-tail operators for each (eta, e).
- **Cone preserved.** The substitution y_i -> q_i y_i + c_i (with q_i, c_i >= 0) has nonnegative coefficients, so
  it maps "A_j f - d_j f >= 0 coefficientwise" to the same statement with bound q_j A_j in coordinate j and leaves
  the other coordinates' bounds intact. Multiplying by e^{s y_i} adds s <= 4 b_i = A_i (1 - q_i) in coordinate i
  only. The result is at most A_i in every coordinate.
- **Truncation.** The kept index set is a box (down-closed), so deletion preserves the cone. The coefficient bound
  a_j <= a_{j with j_i = 0} A_i^{j_i}/j_i! and a union bound over coordinates give "deleted <= (sum_i delta_i) f"
  on [0,1]^k. The induction (1 - delta)^n T^n 1 <= S^n 1 <= T^n 1 uses only that T is positive pointwise and that
  T S^{n-1} 1 lies in the cone. This works for any k.
- **Primitivity.** For (d, e) = (1, +) every factor is strictly positive, and all diagonals are positive. The
  path to all-plus, then one (1, +) step, then the path to the target has length 2R + 1. This holds for any k.
- **Minorant.** The paper's two-node quadrature lemma (B.5) is replaced by an exact finite check plus monotonicity.
  Beyond M (the first integer with q_i <= (M/(M+1))^2 for every i), each term a_i q_i^(r-R-1) r^2 is
  nonincreasing, so G_r r^2 <= G_M M^2 <= 1. This is valid.

## 2. Independent checks I ran

| check | certificate A (R=5, k=5) | certificate B (R=8, k=4) |
|---|---|---|
| exact minorant G_r r^2 <= 1 (my own cutoff, from -ln q >= 1 - q) | passes for r <= 515; max 0.999999999000 at r = 126 (slack 1.0e-9) | passes for r <= 349; max 0.999999999002 at r = 336 |
| q_i, a_i rebuilt from the spec with mpmath | identical to the record | identical |
| true missing mass from pi^2/6 | 1.8743821002e-3; cert uses 1.8744119e-3 (+2.98e-8, valid upper bound) | 2.5813892353e-3; cert +2.98e-8 |
| delta recomputed exactly | 2.847684e-9, equal to the record; the geometric bound dominates the series | 1.302021e-9, equal to the record |
| record lam_low = lo/INFL, lam_high = hi*INFL | yes | yes |
| final test against mpmath exp(u s0) (not Taylor) | margin 4.7312e-8 | margin 1.7938e-8 |
| **third implementation** of the checked Collatz pass (own matrices as Mul.Sub in exact fractions, own weights, outward input enclosures, tensordot, standard (1+u)^n/(1-u)^n bound with 10 spare roundings) | **success, margin 4.7254e-8**, secant 0.8859910 (R1 start vectors) | **success, margin 1.7937e-8**, secant 0.8869963 |
| negative control: red-team start vectors (built for a field 3.4e-8 lower) used at the cert's field | fails, margin -1.8e-8 (as expected, so the check is not vacuous) | n/a |

**Semantic test of cert2.py's operator against a plain transfer matrix.** I ran the packaged cert2.py, unmodified
and copied to scratch, on two small specs (R = 3; k = 2 and k = 5 fast tails). I compared its Perron roots with
my own finite-range transfer matrix (range L = 18, couplings G_r written out explicitly, no tails, no gauge, no
polynomial basis), using the prediction log lambda_cert = log rho_L - beta H_R. The two agree to 3.3e-12 (k = 2)
and 2.7e-11 (k = 5) at both fields. Both differences are below the dropped-range bound (3.9e-12 and 3.4e-11) and
have the expected sign. So the distance bookkeeping, the gauge, the d/e indexing and the weights are right for
k = 5, not just for the paper's k = 2. Files: referee/finite_range.py, referee/k2.json, referee/k5.json.

## 3. Checker logic (cert2.py, redteam2.py)

- The inequality directions are right. L0 is the minimum ratio at H divided by INFL, and U1 is the maximum ratio at
  H + s0 times INFL (cert2.py:175). The test is U1/((1 - delta) L0) < sum_{k<=24} (u s0)^k/k! <= e^{u s0}, together
  with 1 - 2 beta u^2 > 0 (cert2.py:180-185). The field is H = 2 beta u * missing_upper, so tau = H/u.
- The zeta(2) upper bound (cert2.py:65) and redteam2's 2/(2Q+1) tail bound are both valid upper bounds.
- The a priori count is right and generous. My own count is sum(P_i + 1) + 3 roundings, against DEPTH = 99 for A
  and 81 for B. The bound holds for any BLAS summation order and with FMA. Weights and matrix entries are correctly
  rounded, which GAMMA = 1 + 2^-52 covers. The underflow guard (cert2.py:94, :172) makes every product normal:
  prod(min entries) * 1e-60 * e^-4 is about 5e-229.
- redteam2.py rounds outward with nextafter after every operation, without BLAS, so it stays valid even in the
  subnormal range. Its smaller field is valid because its missing-mass bound is valid.
- v1 to v2: the DEPTH formula equals v1's at k = 3, the only redteam change is the minorant range, and
  set_int_max_str_digits affects printing only. All confirmed by diff.

## 4. Nits (no effect on soundness)

1. **README.md:52-53 (Cone).** The note says only why multiplication by exp(s y_i) keeps the other coordinates'
   bounds. It should also say that the substitution y_j -> q_j y_j + (1 - q_j) d maps the bound A_j to q_j A_j in
   every coordinate at once, and that q_j A_j + 4 b_j = A_j. That one line completes the k-tail lemma.
2. **cert2.py:140 comment, "computed/exact within [1/INFL, INFL]".** The lower factor is valid only because round to
   nearest errs by at most u/(1+u), so 1 - u/(1+u) = 1/(1+u). The cruder model |eps| <= u gives (1 - u)^n, which is
   smaller than (1 + u)^-n. Worth one sentence. Numerically irrelevant (about 1e-30).
3. **"Independent" wording (README.md:17, issue_draft.md:4).** Certificate B uses the same method and code as A, with
   different parameters. Implementation 2 is independent in arithmetic and code, but it shares the spec semantics and
   the k-tail restatement. Say "second certificate" and "second implementation". This referee's third pass and
   semantic test now cover the shared parts.
4. **issue_draft.md:4.** It cites "our earlier t_c < 1000/632", but log.md says v1 was never posted. Either drop that
   phrase or say it was unpublished. Also, the Douglas-Mghirbi paper is a Zenodo preprint, so "posted" is more
   accurate than "published".
5. **Margins are thin but honest.** The ratio margin is 4.7e-8, about 1e6 times the rounding allowance. But the
   certificate is very sensitive to the field: start vectors 3.4e-8 off in field already fail. A replay must
   therefore rebuild its start vectors at its own field, as the README already says.

## 5. Novelty (searched 2026-12-10)

No rigorous bound better than beta_c > 631/1000 was found.
- Zenodo 24665146: v2.0.0 (29 Nov 2026) is the latest version shown; the only earlier version is v1.0.0. The
  version list did not render, so a newer version cannot be fully excluded.
- github.com/Apsiape/critical-temperatures README (v2.0.0, Nov 2026): states the same bracket,
  631/1000 < beta_c < 11544/7225.
- physics-commons issue #174 (opened 3 Dec 2026, accepted 10 Dec 2026, 4 comments): reports no certified bound.
  Its best-known list cites only Monroe 1994 (t_c <= 1/0.61128 = 1.6359, weaker) and numerical estimates. It does not
  cite Douglas-Mghirbi. The submission should keep naming both: D-M as the strongest prior bound, Monroe as the one
  the problem lists. A repository search for PC-90018 returns only #174.
- arXiv 2610.36131 and 2611.11546 (Bhattacharya), 2611.41391 (Wang et al.), 2610.39815 (Rajabpour): from the
  abstracts, none gives a numerical bound on t_c. Only the abstracts were read.

Conclusion: t_c < 2500/1589 = 1.573317 appears to be new and improves the strongest known rigorous upper bound by
0.0115. It is still a partial result: the bracket is 0.62587 < t_c < 1.57332, against a target width of 0.006.
Nothing was posted.
