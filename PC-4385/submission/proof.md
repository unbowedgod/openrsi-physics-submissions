# PC-4385: all-order master identities for the mixed and triple-trace sectors, and the common exponential form

## Result

Take tree-level SO(N) N=4 Yang-Mills coupled to N=4 supergravity in four dimensions, with the four-gluon amplitude of
arXiv:2610.12318 Sec. 2.2 (label eq:single_double_tr):
F^ST(s,t) = -g^2/(st) + sum a_{k,q} s^{k-q} t^q and F^DT(s,t) = -kappa^2/s + sum b_{k,q} s^{k-q} (t-u)^q.
Assume what 2610.12318 assumes (six-point supersymmetry Ward identities, tree-level factorization, scalar ("peculiar")
parity) and also the single discrete R-symmetry of arXiv:2610.02124. Apply the 2610.02124 collinear projection to each
colour structure of the six-gluon amplitude. This gives two closed master identities, one mixed and one triple-trace:

**Mixed sector** (colour tr(T^{a2}T^{a3}) tr(T^{a1}T^{a4}T^{a6}T^{a5})):

    (a+c) F^DT(s,a+c) F^ST(a,c) = (s+a) F^DT(s,a) F^ST(s+a,c) + (s+c) F^DT(s,c) F^ST(s+c,a)          (M)

**Triple-trace sector** (colour tr(T^{a1}T^{a4}) tr(T^{a2}T^{a3}) tr(T^{a5}T^{a6})):

    (x2+x3) F^DT(x1,x2+x3) F^DT(x3,x2) - (x1+x2) F^DT(x1,x2) F^DT(x3,x1+x2)
        + (x1+x3) [F^DT(x3,x1) - F^DT(x1,x3)] F^DT(x1+x3,x2) = 0                                        (T)

Both hold identically in the independent variables (s,a,c) and (x1,x2,x3), order by order in the low-energy expansion.
Every other admissible mixed or triple-trace colour structure gives a further identity of the same type
(40 nonzero equations in all, listed in `equations.txt`). The family below satisfies all of them, and (M) and (T)
already fix the solution.

**Theorem.** Let g != 0 and kappa != 0 (the gravitational, or "heterotic", branch). Then every formal solution of
(M) and (T) is the family below. By Sec. 2 and Lemma 2.4, every amplitude obeying the assumptions satisfies (M) and
(T). The family is

    F^ST(s,t) = -(g^2/(st)) e^{E(s,t,u)},    F^DT(s,t) = -kappa^2 / (s (1 + bhat00 s)) e^{E(s,t,u)},
    E(s,t,u) = sum_{r>=1} 4^r bhat_{2r,2r}/(2r+1) (s^{2r+1} + t^{2r+1} + u^{2r+1}),     s+t+u = 0,

with bhat_{k,q} = b_{k,q}/kappa^2, and with bhat00 and the diagonal coefficients bhat_{2r,2r} free. Conversely, every
member of this family satisfies all 40 safe mixed and triple-trace identities, and also the safe single-trace ones.
This is the generating form that 2610.12318 found through a_{7,q} and b_{8,q}, now proved to all orders. In particular
kappa^2 a_{0,0} = 0, ahat_{2k-1,0} = 4^k bhat_{2k,2k}, and the forward limit of F^DT is geometric (rank-one Hankel
matrix). The heterotic string (bhat00 = alpha', bhat_{2r,2r} = 2^{1-2r} zeta_{2r+1} alpha'^{2r+1}) and the IST
amplitudes are members.

## 1. Conventions

- S(s,t) := -st F^ST(s,t)/g^2. Then S(s,t) = S(t,s) (cyclicity, a_{k,q} = a_{k,k-q}) and S(s,0) = 1.
- D(s,t) := -s F^DT(s,t)/kappa^2. Then D(s,t) = D(s,u) with u = -s-t (b_{k,odd} = 0) and D(0,t) = 1.
- Both are formal power series; nothing about convergence is assumed. In these variables (M) and (T) read

      (M)  (a+c) D(s,a+c) S(a,c) = a D(s,a) S(c,s+a) + c D(s,c) S(a,s+c)
      (T)  (x1+x2) D(x1,x2) D(x3,x1+x2) = x1 D(x3,x1) D(x1+x3,x2) + (x2+x3) D(x1,x2+x3) D(x3,x2)
                                            - x3 D(x1,x3) D(x1+x3,x2)

  (`proof_check.py`, Step 0, confirms that these are the normalised colour-structure equations, with ratios
  g^2 kappa^2 and -kappa^4.)

## 2. Derivation of the identities

**2.1 The projection is colour-blind.** arXiv:2610.02124 (Sec. 2) uses the six-point NMHV selected component with
scalar pattern (12,13,14,23,34,24) on legs 1..6 and the scalar-parity difference PP = phibar - phi. It then works on the
collinear locus p6 = p3, s123 = s234 = s345 = 0. With x1 = s23, x2 = s34, x3 = s56 and x4 = -x1-x2-x3, the vanishing
three-particle channels are T in {123, 234, 345, 134, 135, 146}, and the only vanishing two-particle invariant is s36.
A regular, supersymmetric, R-invariant remainder has zero projection there (2610.02124 eq. regular-projection-lemma).
That this applies to the remainder of every safe colour coefficient, including the non-planar channels, is Lemma 2.4
below. Each pole term in a vanishing channel T,
with residue -Delta_6 U_T A_L A_R, leaves the finite weight

    K_T = PP(U_T)/s_T |coll = (eps/2) * ( x2+x3, -(x1+x2), -(x2+x3), x1+x3, x1+x2, -(x1+x3) )
    for T = (123, 234, 345, 134, 135, 146)                    [2610.02124 App. C.1-C.2]

Supersymmetry and these projections act trivially on colour (2610.12318 Sec. 3.1, "Since supersymmetry acts trivially on color"). The same steps therefore apply to
every colour structure c of the SO(N) colour-dressed amplitude, with A_L A_R replaced by the colour-c coefficient of the
internal-colour sum:

    sum_{T} K_T [ A4^col(T, a) A4^col(T^c, a) ]_c |coll = 0.

Here A4^col is the full colour-dressed reduced four-gluon function of 2610.12318 Sec. 2.2 (label eq:single_double_tr). The internal adjoint index
is summed with tr(X T^a) tr(T^a Y) = (1/2)[tr(XY) - (-1)^{|Y|} tr(X Y^R)] (from their completeness relation), using
tr(w) = (-1)^{|w|} tr(w^R) and tr(T^a) = 0. Only gluon exchange contributes to 3|3 channels in the mixed and
triple-trace sectors. Graviton exchange in a 3|3 channel produces only tr(T^3)tr(T^3), the sector excluded in
2610.12318.

**2.2 Admissible ("safe") colour structures.** The argument needs no singularity at the locus other than the six
channels. The only extra vanishing invariant is s36. A gluon pole at s36 occurs exactly when legs 3 and 6 are adjacent
inside one trace, which makes the subtracted remainder unbounded. A graviton pole occurs only with a tr(36) factor. Both
kinds of structure are excluded. The colour structures of (M) and (T) put 3 and 6 in different traces, so they are
safe.

**2.3 Explicit channel content** (`out_key_channels.txt`). For colour tr(23)tr(1465), the contributing channels are
123, 234 and 146, with weights (x2+x3, -(x1+x2), -(x1+x3)) and products F^DT(x1,x4)F^ST(x3,x2),
F^DT(x1,x2)F^ST(x1+x2,x3) and F^DT(x1,x3)F^ST(x1+x3,x2). Using F^DT(x1,x4) = F^DT(x1,x2+x3) and renaming
(x1,x2,x3) -> (s,a,c) gives (M). For tr(14)tr(23)tr(56), channels 123, 234, 134 and 146 give (T).

**2.4 Lemma (colour-by-colour remainder).** Let c be a safe colour structure, A_c the colour-c coefficient of the
six-point superamplitude, and C(c) the set of channels T among the six whose internal-colour sum has a nonzero
c-coefficient. Subtract B_c := A_c - sum_{T in C(c)} R_{T,c}/s_T, with R_{T,c} = -Delta_6 U_T [A4^col(T) A4^col(T^c)]_c,
the four-point factors continued off the cut as functions of their own Mandelstam invariants. Then, near a generic
point P of the locus:
  (i) B_c is regular at P (not just bounded), although up to four dependent channel coordinates vanish there;
  (ii) every pole term R_{T,c}/s_T, including the non-planar T = 134, 135, 146, is supersymmetric and R-invariant,
       and so is B_c;
  (iii) hence PP(B_c)|_P = 0 by 2610.02124 eq. regular-projection-lemma, and the projected pole terms give the
       weights K_T, so sum_T K_T [A4^col A4^col]_c |coll = 0.

*Proof.* Work in the 2610.02124 App. B chart: 8 coordinates xi, in which every bracket and every Mandelstam invariant
is a polynomial. Its gauge fixing is nondegenerate at P (<12> = [34] = 1, and the first components of lambda_3..6
equal 1), so the chart is a local section near P. The chart is affine, so the local ring O_P of regular functions at P
is trivially a regular local ring, hence a UFD.

(i) Locality, as assumed in 2610.12318 and 2610.02124, says A_c is singular only on the physical factorization channels
of c, with simple poles. We also use an assumption not stated so far: the only states exchanged are those of the N=4
vector multiplet and the N=4 gravity multiplet (the multiplets of the 2610.12318 setup). A two-particle channel s_ij
is physical for c only if i, j are adjacent in a trace (gluon exchange) or c contains tr(ij) (gravity multiplet). A
three-particle 3|3 channel feeds the mixed and triple-trace sectors only through gluon exchange (Sec. 2.1). Since c is safe, s36 is not a channel of c, so A_c has no
singularity on s36 = 0 (and none at <36> = 0 or [36] = 0, which lie on it). At P, every other two-particle invariant
and the four non-vanishing three-particle invariants are nonzero (`lemma_check.py` (1)). So A_c = N/(Q prod_{T in C(c)} s_T)
with N, Q in O_P and Q(P) != 0. The continued R_{T,c} are regular at P: each channel separates 3 from 6, so the
four-point factors depend only on x1..x4, x1+x2, x2+x3, x1+x3 and the corresponding two-particle invariants, all
nonzero at P. Let M := B_c prod_{T in C(c)} s_T, which lies in O_P. On the divisor {s_T = 0}, away from the other
channels, tree-level factorization says the residue of A_c equals R_{T,c}, so M vanishes there. That set is dense in
the divisor germ, because the divisors are distinct, so M vanishes on all of it. Each s_T has a nonzero gradient at
P, so it is a smooth germ and a prime element of O_P (Hadamard). Hence s_T | M. The six gradients have rank 5, so
the channel coordinates are dependent and their divisors are not normal-crossing. But every pair of gradients is
independent (`lemma_check.py` (1), four random exact rational locus points). Exact sample points suffice for a
generic P: the locus is irreducible and rationally parameterised by (xi3, xi5, xi6), and each property used from part
(1) is the non-vanishing of a rational function on it (a gradient, a 2x2 minor, an invariant), so one exact point where
it is nonzero makes it nonzero on a dense Zariski-open subset of the locus. The identities of part (2) are proved by
the argument in (ii); the single random exact spinor configuration in `lemma_check.py` (2) is only a check of them.
The second referee re-verified parts (1) and (2) symbolically, on the whole locus and with generic symbolic spinors
(`lemma_check_symbolic.py`, output in check_output.txt). Associate primes would have proportional gradients at P, so
the s_T are pairwise non-associate primes of a UFD, and their product divides M. This unique-factorisation step is the
argument arXiv:2610.02124 sketches for its six gravity channels (App. B, "Local kinematics and regularity"); what is
new here is applying it to each safe colour structure, where s36 is absent. So B_c is in O_P. Factoring
out Delta_6 is colour-blind and uses only the rank-2 spinor matrices (2610.02124 App. local-regularity), so the
coefficients of the reduced remainder are regular at P.

(ii) U_T = hatGamma_T^1 hatGamma_T^2 Gamma_{T,1'} Gamma_{T,2'} is a product of four Grassmann-odd linear forms, for any
triple T = (abc), planar or not. Qbar = sum_i lt_i d/d eta_i kills hatGamma_T, since [ab]lt_c + [bc]lt_a + [ca]lt_b = 0
(Schouten), and hatQbar kills Gamma_T in the same way. The multiplicative supercharges are killed by Delta_6. So
Delta_6 U_T f is supersymmetric for any scalar function f. R flips the sign of hatGamma^1 and swaps the two
Grassmann-odd factors Gamma_{1'}, Gamma_{2'}, so R U_T = (-1)(-1) U_T = U_T. Neither argument uses planarity. The
colour factor [A4^col A4^col]_c is a scalar in the Grassmann variables, so each R_{T,c}/s_T is supersymmetric and
R-invariant. A_c is too, because supersymmetry and R act trivially on colour and R is imposed on the full amplitude.
Hence B_c is too. `lemma_check.py` (2) checks R U_T = U_T and both annihilations by explicit Grassmann algebra for all
six T. Two admissible continuations differ by s_T V_T with V_T regular, which changes B_c by a regular, supersymmetric,
R-invariant term with zero projection. So the result does not depend on the continuation, as in 2610.02124.

(iii) For each T, PP(U_T) is divisible by s_T as a polynomial in the chart (`lemma_check.py` (3), all six T, exact
polynomial division). So K_T = PP(U_T)/s_T is regular, and its locus values are those of Sec. 2.1
(`kt_check.py`, recomputed independently). Scalar parity on A_c (Sec. 5) gives PP(A_c) = 0. PP(B_c) -> 0 by (i), (ii)
and the regular-projection lemma, which concerns only the Ward space at the locus and is colour-blind. The pole
terms give sum_T K_T [A4^col A4^col]_c. QED.

The lemma uses no physics input beyond the 2610.12318 setup, the discrete R of 2610.02124 and scalar parity on each
safe colour coefficient (Sec. 5). Its conclusion is stronger than in 2610.02124's gravity case, which has an s36 pole
and so obtains only boundedness. Safe structures have no s36 pole, so their remainder is regular.

## 3. Proof of the theorem

**Step 1: the single-trace function is exponential.** Let h(s) := D(s,0) = D(s,-s) and T(s,t) := D(s,t)/h(s). (M) is
linear and homogeneous in D(s, ·) at fixed first argument, so (M) holds with D replaced by T. Also T(s,0) = 1,
T(0,t) = 1 and T(s,t) = T(s,-s-t). Apply d/ds to (M) at s = 0 and write tau(y) := d_s T(0,y). Using S symmetric and
T(0,·) = 1:

    (a d_a + c d_c) log S(a,c) = (a+c) tau(a+c) - a tau(a) - c tau(c).

The left side is the Euler operator, which multiplies the degree-n part of log S by n, so log S is fixed by tau. Because
T(s,t) = T(s,-s-t), tau is even. With tau(y) = sum_q tau_q y^q (q even), the q = 0 term drops out and

    log S(a,c) = sum_{q>=2 even} tau_q/(q+1) [ (a+c)^{q+1} - a^{q+1} - c^{q+1} ]
               = -sum_q tau_q/(q+1) ( a^{q+1} + c^{q+1} + u^{q+1} ),   u = -a-c.

From the conventions, d_s D(0,t) = -f^DT(0,t)/kappa^2 = -sum_q bhat_{q,q} (2t)^q and h'(0) = -bhat00. Hence
tau_q = -2^q bhat_{q,q} for q >= 2, and log S = E(s,t,u) with exactly the coefficients 4^r bhat_{2r,2r}/(2r+1).
So F^ST = -(g^2/(st)) e^E.

**Step 2: the double-trace function equals h(s) e^E.** By Step 1, log S(a,c) = Psi(a+c) - Psi(a) - Psi(c) with
Psi' = tau and Psi(0) = 0. Then S(a,c)S(s,a+c) = S(s,a)S(c,s+a) = S(s,c)S(a,s+c) = Omega, where
Omega = exp(Psi(s+a+c) - Psi(s) - Psi(a) - Psi(c)) is invertible. Write T = R·S and divide (M) by Omega:

    (a+c) R(s,a+c) = a R(s,a) + c R(s,c).

For each s, rho(t) := t R(s,t) is therefore additive. An additive formal power series is linear, so R(s,t) = R(s,0) = 1.
Hence T = S and D(s,t) = h(s) e^{E(s,t,u)}.

**Step 3: the forward limit is geometric.** Set x2 = 0 in (T). Using D(0,·) = 1:

    x1 D(x3,x1) [h(x1) - h(x1+x3)] = x3 D(x1,x3) [h(x3) - h(x1+x3)].

The O(x3) term gives the Riccati equation s h'(s) = h(s)(h(s) - 1), with h(0) = 1. Order by order,
(k-1) h_k = sum_{j=1}^{k-1} h_j h_{k-j}. So h_1 = -bhat00 is free and the solution is h(s) = 1/(1 + bhat00 s).
Therefore F^DT = -kappa^2/(s(1+bhat00 s)) e^E. QED.

**Converse.** Substituting the family into any safe colour equation leaves a factor e^{E_L + E_R} in each channel. On
the locus, each vanishing channel's two sub-amplitudes carry the invariants x1, x2, x3, x4 once each plus one pair +-y.
For example, 123|456 has (x2+x3, x1, x4 | -(x2+x3), x3, x2). So for every odd n the sum of n-th powers is
x1^n + x2^n + x3^n + x4^n in all six channels, and e^E is a common factor. The remaining seed identities, with
F^ST = -g^2/(st) and F^DT = -kappa^2/(s(1+b s)) for arbitrary b, are finite rational identities. They hold exactly for
every safe colour structure: mixed, triple and single trace (`check_seed.py`). As a consistency check, the only
structures that fail are exactly the unsafe ones, where an s36 gluon pole is present.

**Independent confirmation of uniqueness (no analytic step used).** At degree n each equation is L_n(new coefficients)
plus a polynomial in lower ones, with a fixed linear map L_n. Its kernel was bounded from above exactly (rank mod
2^61-1 at random integer points, which cannot overestimate the rank over Q). For every n = 1..40 it equals the family's
count: 1 for odd n, 0 for even n (`out_kernel_mix_triple_40.txt`, `fastkernel.py`). The mixed equations alone leave one
extra direction per degree, exactly the free forward limit h(s) that Step 3 removes. The triple-trace equations alone
leave about n/2.

## 4. Reproduction of the published orders

Solving all 40 safe mixed and triple-trace identities order by order, in exact rationals and with no ansatz
(`orders.py`), leaves exactly bhat00, bhat22, bhat44, bhat66 and bhat88 undetermined through degree 9. This matches the
five seeds of 2610.12318. For two random rational choices of these seeds, all 40 non-trivial printed coefficients of
2610.12318 are reproduced exactly: the Sec. 4.1 tables eq:SUSY_akq (20 a_{k,q}, k <= 7) and eq:SUSY_bkq (20 b_{k,q},
k <= 8), in terms of the 5 seeds. The symbolic expansion of the family reproduces the same 40 (`family_vs_paper.py`).
The scripts report 45 because they also compare the 5 seeds b00, b22, b44, b66 and b88, which match by construction.
The second referee re-expanded all 40 independently (referee_report2.md, Sec. 3), and at the heterotic seeds
b00 = alpha', b22 = zeta3 alpha'^3/2, b44 = zeta5 alpha'^5/8 the relations give the heterotic string's values
(2610.12318 eq:heterotic_coefficients; checked for b10, b20, b32, a10, a31, a41).

## 5. What is and is not established

- **Proved, given the stated assumptions:** necessity, to all orders. Any heterotic-branch tree amplitude obeying them
  satisfies (M) and (T) (Sec. 2 with Lemma 2.4), and so has the exponential form (Sec. 3). The family solves every
  identity derived here.
- **Assumptions beyond 2610.12318:**
  - The discrete R-symmetry R of 2610.02124.
  - Scalar parity for every mixed and triple-trace colour structure (2610.12318 imposes it on the tr(12)tr(3456) and
    tr(12)tr(34)tr(56) assignments it uses).
  - None further. The colour-by-colour transfer of the 2610.02124 regular-remainder lemma, which an earlier draft
    took as an assumption, is now proved as Lemma 2.4. It covers regularity at P where several dependent channels
    vanish together, and supersymmetry and R-invariance of the non-planar subtractions 134, 135 and 146. It uses only
    tree-level locality and factorization, which 2610.12318 already assumes, with only the N=4 vector and gravity
    multiplets exchanged (stated in the proof of Lemma 2.4). Supporting evidence, independent of the
    lemma: K_T recomputed from scratch (`kt_check.py`); the heterotic seed solves every safe equation and fails exactly
    the unsafe ones; all 40 non-trivial printed 2610.12318 coefficients are reproduced.
- **Not proved:** that every member of the family extends to a full six-point amplitude obeying all Ward identities at
  generic kinematics (existence or sufficiency). Our identities are the collinear-locus subset of the constraints.
- **Not treated:**
  - The type-I branch (kappa = 0).
  - The tr(T^3)tr(T^3) sector.
  - U(N) or SU(N) colour.
- **Scope:** the colour algebra treats SO(N) trace structures as independent (generic N), as in 2610.12318.

## Sources (all opened)

- Y.-t. Huang, S.-L. Wan, Z.-H. Wang, S.-Y. Zhou, "Infrared Consistency and the Uniqueness of String Amplitudes",
  arXiv:2610.02124, https://arxiv.org/abs/2610.02124 (TeX source: Sec. 2, App. A-C).
- L.-Y. Chiang, Y.-t. Huang, H.-C. Weng, "Cornering the Heterotic String", arXiv:2610.12318,
  https://arxiv.org/abs/2610.12318 (TeX source: Sec. 2.2 (eq:single_double_tr, eq:ST-convention, eq:DT-convention), Sec. 3-4, ancillary notebook listing).
