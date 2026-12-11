# PC-1199: certified spectral gaps of the dual transfer matrix of the self-dual kicked Ising chain, t <= 10

**Claim: partial result.** This does not prove or disprove the uniform-in-t conjecture. It gives computer-assisted,
rigorous gap bounds at finite t:

- (A) certified intervals for Delta(t; sigma, hbar) at 60 parameter points for each t <= 8 (480 in all), and at 5 points for t = 9;
- (B) for every t <= 10, one certificate that holds for **every sigma >= 4 and every real hbar** at once (for t <= 8 also for every sigma >= 3);
- (C) the numbers of eigenvalues +1 and -1 (BKP Table I) certified for all t <= 10, which makes lim_{L->inf} K_bar(t, L) rigorous for the even t <= 10.

All lower bounds are strictly positive. In particular, for every sigma >= 4 and every hbar,

    min_{1 <= t <= 10} Delta(t; sigma, hbar) >= 0.058750      (attained at t = 8; t = 10 gives 0.073219).

## 1. Model and gap

The model is as in the catalog: U = exp(-i b sum_j sigma^x_j) exp(-i sum_j [J sigma^z_j sigma^z_{j+1} + h_j sigma^z_j]), periodic chain of L sites,
|J| = |b| = pi/4, h_j iid N(hbar, sigma^2), and K_bar(t, L) = E|Tr U^t|^2 = Tr T^L. The certified matrix is the one of
Bertini, Kos and Prosen (BKP, arXiv:1805.00931):

    T = (W x conj W) O_sigma   on (C^2)^{x t} x (C^2)^{x t},
    W = exp(-i pi/4 M_x) U_0 exp(-i hbar M_z),   U_0 = diag((-1)^{(number of domain walls)/2}),
    O_sigma = exp[-(sigma^2/2) (M_z x 1 - 1 x M_z)^2].

Here U_0 is BKP's exp[i pi/4 sum_tau (s^z_tau s^z_{tau+1} - 1)] written out; it is real and equals +-1. The gap is

    Delta(t; sigma, hbar) = 1 - max{ |lambda| : lambda eigenvalue of T, |lambda| < 1 }.

**End-to-end check of the model (code/check_duality.py).** E|Tr U^t|^2 was computed exactly from the catalog's
definition of U and compared with Tr T^L. As a function of each h_j, |Tr U^t|^2 is a trigonometric polynomial with
integer frequencies |k| <= 2t. A DFT on the grid h_j in (2 pi/(4t+1)) Z gives its coefficients, and
E e^{ikh} = e^{ik hbar - sigma^2 k^2/2}. The two sides agree to 4e-15 (relative) for t = 1..4, L = 3..5
(t = 4: L = 3, 4), sigma = 0.7, hbar = 0.3, and for all four sign choices (J, b) = (+-pi/4, +-pi/4).

**The sign choices do not matter.**
- b -> -b is conjugation by prod_j sigma^z_j.
- (J, b, h) -> (-J, -b, -h) is complex conjugation, which leaves |Tr U^t|^2 unchanged.
- h -> -h is conjugation by prod_j sigma^x_j, and it maps N(hbar, sigma^2) to N(-hbar, sigma^2).

So all sign choices have the same K_bar(t, L) for every L. Two matrices with Tr A^L = Tr B^L for all large L have
the same nonzero eigenvalues with multiplicities, so they have the same gap.

Likewise the gap is even in hbar (spin flip) and pi-periodic in hbar (exp(-i pi sigma^z) = -1 is a global phase), so
hbar in [0, pi/2] covers every hbar. The grid uses hbar <= 1.2.

## 2. Results

### (A) Points (results/tables.md, results/gaps_certified.csv)

The grid, for each t = 1..8:
- hbar = 0 at sigma = 0.05, 0.10, ..., 0.80 (step 0.05) and at sigma = 1.0, 1.5, 2.0, 3.0;
- hbar in {0.1, 0.3, 0.6, 0.9, 1.2} at sigma = 0.1, 0.2, ..., 0.8.

That is 60 points per t and 480 in all, every one certified. For t = 9, five points at hbar = 0 (sigma = 0.2, 0.4, 0.6, 0.8) and (sigma, hbar) = (0.5, 0.3), all certified:
- sigma = 0.2: [0.071544, 0.071545]; sigma = 0.4: [0.215162, 0.215164]; sigma = 0.6: [0.241129, 0.241130];
- sigma = 0.8: [0.237084, 0.237085]; (0.5, 0.3): [0.240984, 0.240985]. Each statement is for the exact
decimal values of sigma and hbar. Interval widths are at most 1.0e-4, mostly about 1e-9.

Observations from the certified intervals:
- t = 8 has the smallest gap of t <= 8 at every grid point. At five points with sigma <= 0.2 and hbar > 0 it ties
  with other t to 6 decimals. Examples at hbar = 0: sigma = 0.5 gives Delta in [0.053687, 0.053688]; sigma = 0.05
  gives [0.001577, 0.001578].
- The gap goes to 0 as sigma -> 0, as expected for the clean limit. At hbar = 0, t = 1 has Delta = 1 - e^{-sigma^2}
  (its eigenvalues other than 1 are +-i e^{-sigma^2} and e^{-2 sigma^2}, checked numerically). This value lies inside the certified interval:
  - for t = 1, 2, 3, 4, 6, 7 at every sigma <= 0.45;
  - for t = 1, 2, 3 up to sigma = 0.8.

### (B) Every sigma >= sigma0 and every hbar (results/strong_disorder.md)

| t | sigma >= 3 | sigma >= 4 | #(+1) | #(-1) |
|---|---|---|---|---|
| 1 | [0.999825, 1.000000] | [0.999999, 1.000000] | 1 | 0 |
| 2 | [0.499857, 0.500143] | [0.499999, 0.500001] | 2 | 0 |
| 3 | [0.499662, 0.500239] | [0.499999, 0.500001] | 5 | 0 |
| 4 | [0.292706, 0.292894] | [0.292893, 0.292894] | 7 | 0 |
| 5 | [0.291905, 0.293765] | [0.292892, 0.292895] | 9 | 0 |
| 6 | [0.216165, 0.216992] | [0.216578, 0.216579] | 13 | 2 |
| 7 | [0.291716, 0.293821] | [0.292892, 0.292895] | 14 | 0 |
| 8 | [0.054564, 0.062945] | [0.058750, 0.058759] | 18 | 0 |
| 9 | not certified | [0.236582, 0.236601] | 18 | 0 |
| 10 | not attempted | [0.073219, 0.073231] | 22 | 2 |

Both bounds hold at every sigma >= sigma0 and every hbar. As sigma -> infinity, T restricted to the equal-magnetisation
space K tends to P_K (W x conj W) P_K, which is independent of sigma and hbar. So lim_{sigma->inf} Delta(t; sigma, hbar)
exists. The sigma = infinity matrix also satisfies the bound of section 3.5, so the limit lies inside the
sigma >= 4 interval. Numerically:
- 1 - 1/sqrt(2) = 0.2928932 for t = 4, 5, 7;
- 1/2 for t = 2, 3;
- 0.2165785 for t = 6; 0.0587546 for t = 8; 0.2365918 for t = 9; 0.0732246 for t = 10.

t = 8 and t = 10 have gaps 3-5 times smaller than t = 7 and t = 9. Compare the even-odd effect that BKP report
for t = 9..15 (their Fig. 3). t = 2, 4, 6 do not show it.

### (C) Unimodular counts and lim_{L->inf} K_bar(t, L)

The certified counts of eigenvalues +1 and -1 are:

| t | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|
| #(+1) | 2 | 5 | 7 | 9 | 13 | 14 | 18 | 18 | 22 |
| #(-1) | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 2 |

They are the same at every certified point and equal BKP Table I, which BKP obtained by power iteration. By BKP
Prop. 1-2, the unimodular eigenvectors are the operators A with [A, M_x] = [A, M_z] = 0 and U_0 A U_0 = +-A. These
conditions do not involve sigma or hbar, and the unimodular eigenvalues are semisimple. So the counts hold for all
sigma > 0 and all hbar, and

    lim_{L->inf} K_bar(t, L) = #(+1) + (-1)^L #(-1).

For even t this gives 2, 7, 13 + 2(-1)^L, 18 and 22 + 2(-1)^L at t = 2, 4, 6, 8, 10. For odd t, BKP proved the
values (2t - 1 for t <= 5, 2t for t >= 7); they are reproduced here.

Note: BKP conjecture 2t + 1 only for even t > 11 (their eq. for K_even). The catalog text of the companion problem
PC-1200 drops the "t > 11", and the certified values at t = 6, 8, 10 differ from 2t + 1.

### What is not shown

- Nothing about inf over all t. This is finite-t evidence only.
- Nothing at finite sigma < 3 between the grid points. No Lipschitz covering in (sigma, hbar) was done: with
  eigenvector condition numbers of 1e2..1e7, a covering at t = 8 would need roughly 1e4-1e5 boxes per unit area.
- Nothing for t >= 11. At finite sigma, t = 9 is the limit of this hardware: about 45 min per point, blocks up to
  n = 3364. t = 10 at finite sigma would need blocks of n = 11025, about 1.9 GB for one complex matrix.

## 3. Method

### 3.1 Symmetry blocks

Let Pi be the cyclic shift and R the reflection of the t-site chain. Both commute with M_x, M_z and U_0, so the
left actions (Pi x 1, R x 1) and the right actions (1 x conj Pi, 1 x conj R) commute with T. The space splits into
blocks labelled by pairs (l1, l2) of D_t irreps:
- k = 0 with R = +-1;
- 0 < k < t/2: a 2-dim irrep, represented by its momentum-k subspace, multiplicity 2;
- k = t/2 with R = +-1.

Each block is T_{l1 l2} = (W_l1 x conj W_l2) diag(o), with W_l = V_l^+ W V_l and o = exp(-2 sigma^2 q^2), where
2q is the magnetisation difference. The antilinear map a -> a^+ sends block (l1, l2) to (l2, l1) with conjugate
spectrum, so only l1 <= l2 is computed.

The certified matrix is the exactly similar T' = O^{1/2} (W_l1 x conj W_l2) O^{1/2}. The eigenvector matrix of T
has condition number up to 1e86 at sigma >= 1, because the columns are graded by o; for T' it is about 1e2..1e7.

### 3.2 Disc arithmetic

All matrices are midpoint-radius complex disc matrices.
- A product of enclosures gets the a-priori rounding bound 4(n + 2) u |A||B| (u = 2^-53).
- Every computed radius is multiplied by 1 + 8(n + 4) u, with an absolute slack of 1e-290.
- The entries of V_l (cos and sin of 2 pi k/t, normalisations), of exp(-i pi/4 sigma^x), of exp(-i hbar m) and of
  O^{1/2} come from mpmath at 60 digits, rounded, each with its own radius.

This assumes IEEE-754 double precision with round-to-nearest and a BLAS that obeys the standard error model
(OpenBLAS zgemm). It does not use directed rounding.

### 3.3 Gershgorin certificate (code/kim_cert.py)

Take X = LAPACK eigenvectors of mid(T') and R ~ X^{-1}. Enclose C = R T' X and E = I - R X, and require
eps = ||E||_inf < 1/2. Then

    X^{-1} T' X = (I - E)^{-1} C = C + F,   ||F||_inf <= eps/(1 - eps) ||C||_inf,

and the Gershgorin discs of C + F contain the spectrum.

When X is close to defective, a split basis is used instead: eigenvectors for the large eigenvalues plus an
orthonormal basis of the complementary invariant subspace (from the left eigenvectors). The block S is then handled
by Feingold-Varga block Gershgorin, with a Neumann-series resolvent bound built from rigorous norms of C_SS^(2^j)
(j <= 6). At finite sigma no grid point needed this fallback.

### 3.4 The eigenvalues +-1 (code/exact_ops.py, code/run_point.py)

By BKP Prop. 2, every operator A with [A, M_x] = [A, M_z] = 0 and U_0 A U_0 = +-A is an eigenvector of T with
eigenvalue +-1, for every sigma and hbar. The operators used here are:
- the D_t-sector projectors;
- |a><b| for singlet vectors a, b (M_x a = M_z a = 0, U_0 a = +-a) in one-dimensional D_t sectors, found as exact
  integer null vectors; the eigenvalue is the product of the two U_0 signs. These include BKP's Z = |psi><psi| and
  the phi = pi pairs at t = 6 and 10;
- BKP's t = 8 triplet projector Z'.

Every defining property is checked in exact integer or rational arithmetic. The totals reproduce BKP Table I for
every t <= 10.

In each block, let n_+ and n_- be the numbers of linearly independent projections of these operators. Certification
then requires two things:
- the discs whose centres lie within 1e-6 of +1 or of -1 are disjoint from every other disc;
- there are exactly n_+ and n_- of them.

By Gershgorin's counting theorem, the union of these discs then holds exactly n_+ + n_- eigenvalues. It already holds
the n_+ + n_- known eigenvalues +-1 (no other disc reaches the unit circle), so it holds nothing else. Every other
eigenvalue has |lambda| <= rho_upper, the largest |z| over all other discs. Across blocks:
- the gap lower bound is 1 - max rho_upper;
- the gap upper bound comes from the connected component of the disc with the largest |c| - r. That component
  contains an eigenvalue with |lambda| >= min(|c| - r) over the component.

The ranks n_+-, n_- are computed with a floating-point SVD. This is the one step not done in disc arithmetic. Its
margin (code/rank_margin.py, all t <= 10): every computed singular value is >= 0.915, and none lies in (0, 1e-6].
With entry errors near 1e-13, Weyl's inequality makes the rank lower bound safe by about 12 orders of magnitude.

### 3.5 Every sigma >= sigma0 at once (code/kim_inf.py)

Let K = {q = 0} be the equal-magnetisation index set. On K x K, T' equals A = W x conj W at hbar = 0, for every sigma
and hbar. Off it, T'_ij = w_i U0_ij phi_j w_j, with w_i = exp(-sigma^2 q_i^2) and |phi_j| = 1. Since q is an integer,
setting v = 1 on K and v = exp(-sigma0^2 q^2) off K gives

    |T' - P_K A P_K|_ij <= |U0_ij| v_i v_j   for every sigma >= sigma0 and every hbar.

The certificate uses the similarity diag(X, I), with X the eigenvectors of A_KK (or the split basis of 3.3):
- the K rows are discs of R A X, with the off-K coupling added to the radius through |R| |U0| v;
- the off-K rows are discs centred at 0, with radius from |U0| v.

|U0| <= |W1| x |W2| is applied by matrix-vector products and never formed. The counting argument of 3.4 is unchanged,
because the exact eigen-operators live in K.

The radius cap for the clusters at +-1 was 1e-3 at sigma0 = 4 and 0.1 at sigma0 = 3. Any cap below 1 is rigorous,
because the clusters must also be disjoint from every other disc.

## 4. Independent checks

- **R2, other constructions.**
  - code/num_gap.py: translation-only blocks, spin bit 1 = up, factor order exp(-i hbar M_z) U_0 exp(-i pi/4 M_x),
    numpy phases, kick by tensor contraction, ARPACK or dense eigenvalues; not rigorous.
  - code/check_full.py: the full 4^t matrix with no symmetry, for t <= 5.
  - Results: all 485 certified points (480 at t <= 8, 5 at t = 9), and 4 points (sigma, hbar) with sigma >= sigma0 for each of the 18 certified
    strong-disorder certificates. Every independent value lies inside its certified interval (tolerance 1e-9).
    At t <= 5 the full-matrix gap and the +-1 counts also agree (300 points).
- **Literature.** At t = 9, hbar = 0, the values match BKP Fig. 3 (left panel) within plotting accuracy:
  - sigma = 0.5: 0.24345 here (numerical, num_gap.py) vs about 0.244 read off the figure;
  - sigma = 0.6: certified [0.241129, 0.241130] vs about 0.241;
  - sigma = 0.8: certified [0.237084, 0.237085] vs about 0.237.
- **R3, clean replay.** A fresh copy of the code (with the later, simplified exact_ops.py) replayed every t <= 7
  grid point, four t = 8 points, and the sigma0 = 4 certificates for t <= 9. Every bound and count is bit-identical
  to production. This was the same machine and libraries, so it checks reproducibility, not platform independence.

check_output.txt lists all of these from the stored data.

## 5. Sources (all opened)

- B. Bertini, P. Kos, T. Prosen, Exact Spectral Form Factor in a Minimal Model of Many-Body Quantum Chaos, PRL 121,
  264101 (2018), arXiv:1805.00931. Used: the definition of T, Prop. 1-2, Table I, Fig. 3, the supplement's extra
  operators, and eqs. for K_odd and K_even.
- A. Flack, B. Bertini, T. Prosen, Statistics of the spectral form factor in the self-dual kicked Ising model, PRR 2,
  043403 (2020), arXiv:2009.03199. Used only for the sentence where they assume the gap stays finite for all t,
  checked by exact diagonalisation at small t, and for their Fig. 6, which concerns a different (first-moment) matrix.
- Physics Commons catalog entry PC-1199, https://openrsi.foundation/openrsi-physics/data/commons_founding.json

## 6. Reproduce

Python 3.11 with numpy, scipy and mpmath. Single-threaded BLAS is enough. From submission/code:

```
python check_duality.py                       # model check, about 1 min
python run_point.py 8 0.5 0                   # one certified point (t = 8: about 4 min)
python run_grid.py ../data/tasks_le8.txt OUT 0 1       # the whole t <= 8 grid (hours on one core)
python run_grid.py ../data/tasks_t9.txt OUT9 0 1       # t = 9 points, about 45 min each
python run_inf.py 1,2,3,4,5,6,7,8,9,10 4 inf.jsonl     # sigma >= 4 certificates (t = 10: about 25 min)
python run_inf.py 1,2,3,4,5,6,7,8,9 3 inf3.jsonl 0.1   # sigma >= 3 certificates
python r2_compare.py R2 0 1 ../data/cert_le8_w0.jsonl ...   # R2 for points
python r2_inf.py r2inf.jsonl ../data/cert_inf.jsonl          # R2 for strong disorder
python rank_margin.py 10
python summarize.py ../results ../data/cert_le8_w*.jsonl ../data/cert_t9*.jsonl
python summarize_inf.py ../results ../data/cert_inf.jsonl ../data/cert_inf_s3.jsonl
python make_check_output.py ../data > ../../check_output.txt
```
