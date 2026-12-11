# Bond-energy Griffiths inequality on theta-type graphs for every N, including odd N ≥ 5

**Problem.** Physics Commons Problem 64 (frontier task `frontier-on-rotor-griffiths2`; founding twin PC-621): for O(N) rotors with N ≥ 3 and ferromagnetic pair couplings, is the covariance of two nonnegative polynomials in the spin dot products ever negative?

**Claim type.** Partial result. No counterexample is found. One new special case of the inequality is proved for every N, and one natural proof route is shown, with a certified example, to fail.

## 1. Setting

Let $G=(V,E)$ be a finite graph, $N\ge 2$, $\lambda=N/2-1$, and let $J_e\ge0$. The O(N) model is

$$\mu_{G,J}(d\sigma)=Z^{-1}\exp\Big(\sum_{xy\in E}J_{xy}\,\sigma_x\cdot\sigma_y\Big)\prod_{x\in V}\omega(d\sigma_x),$$

where $\omega$ is the uniform probability on $S^{N-1}$. For an edge $e=xy$ put $s_e=\sigma_x\cdot\sigma_y$.

We use the notation and results of Tomar [T] (hexagon:2611.01234, version 3):

- $\mu_N(dt)\propto(1-t^2)^{(N-3)/2}dt$ is the law of $\sigma\cdot\sigma'$.
- $\tilde C_a$ is the Gegenbauer polynomial $C^\lambda_a$ normalised by $\tilde C_a(1)=1$, and $d_a$ is the dimension of the degree-$a$ spherical harmonics.
- $k_a(J)=\int e^{Jt}\tilde C_a(t)\,\mu_N(dt)$, so that $e^{J\sigma\cdot\sigma'}=\sum_a k_a(J)\,d_a\tilde C_a(\sigma\cdot\sigma')$ ([T, (3)]).
- $r_a(J)=\partial_J\log k_a(J)$.
- $p_a=\sqrt{d_a}\,\tilde C_a$ is an orthonormal basis of $L^2(\mu_N)$, and $X$ is the matrix of multiplication by $t$ in it.

A **two-terminal network** $H$ with terminals $x,y$ has kernel

$$K_H(\sigma_x\cdot\sigma_y)=\int\prod_{e\in E(H)}e^{J_es_e}\prod_{z\ne x,y}\omega(d\sigma_z).$$

Parallel composition multiplies kernels. For a path $P$, $K_P=\sum_a d_a\rho^P_a\tilde C_a$ with $\rho^P_a=\prod_{g\in P}k_a(J_g)>0$.

**Class $\mathcal K$** ([T, Def. 4.4]) consists of the entire functions $K(t)=Ce^{\sigma t}\prod_n(1+t/\zeta_n)$ with $C>0$, $\sigma\ge0$, $\zeta_n\ge1$ and $\sum1/\zeta_n<\infty$. Two of its properties are used here:

- [T, (K1)]: if $K\in\mathcal K$, then $K(X)=[\langle p_a,Kp_b\rangle]$ is totally nonnegative.
- [T, (K2)]: $\mathcal K$ is closed under products.

**General-N status of Tomar's Section 4.** Tomar states Section 4 (Lemmas 4.2 and 4.3, Definition 4.4, (K1) and (K2)) under "Throughout this section N = 4". None of these proofs uses N = 4, and we use them for general N on the following grounds:

- Lemma 4.2 uses only the Gegenbauer expansion and orthogonality.
- (K1) uses only that $X$ is tridiagonal with zero diagonal, nonnegative off-diagonal entries and spectrum in $[-1,1]$. This holds for the Jacobi matrix of $\mu_N$ at every $N$, because the compression of multiplication by $t$ to any span of the $p_a$ has Rayleigh quotients in $[-1,1]$. So $I+X/\zeta$ is a positive-semidefinite nonnegative tridiagonal matrix for $\zeta\ge1$.
- (K2) is elementary.
- Lemma 4.3 uses Lemma 2.2, which is stated "for every N ≥ 2", together with Karlin's composition formula.

Tomar's own remark that the theta proof "works for every even N" relies on the same generality. Section 2 of [T] (Lemmas 2.2–2.4 and Proposition 2.1) is stated for $N\ge2$.

A **generalized theta graph** consists of two vertices $x\ne y$ joined by internally vertex-disjoint paths $P_1,\dots,P_k$, $k\ge2$. A path of length one is a single edge $xy$.

## 2. Results

**Lemma 1 (two-edge paths lie in $\mathcal K$ for every N).** Let $P$ be the path $x-w-y$ with couplings $J_1,J_2\ge0$, and put $A=J_1^2+J_2^2$ and $B=2J_1J_2$. Then for every $N\ge2$:

$$K_P(t)={}_0F_1\!\big(;\tfrac N2;\tfrac{A+Bt}{4}\big)=\prod_{k\ge1}\Big(1+\frac{A+Bt}{j_{\lambda,k}^2}\Big),$$

where $j_{\lambda,k}$ are the positive zeros of the Bessel function $J_\lambda$. When $B>0$ the zeros of $K_P$ are $t_k=-(j_{\lambda,k}^2+A)/B\le -A/B\le-1$. Hence $K_P\in\mathcal K$, and also when $B=0$.

**Theorem 2 (theta graphs, every N).** Let $G$ be a generalized theta graph, $N\ge2$ and $J\ge0$. Let $e\in P_i$ and $f\in P_j$ be edges.

1. If $i=j$, then $\mathrm{Cov}(s_e,s_f)\ge0$.
2. If $i\ne j$ and every other path $P_m$ ($m\ne i,j$) has length at most 2, then $\mathrm{Cov}(s_e,s_f)\ge0$.
3. If every path other than $P_j$ has length at most 2, then $\mathrm{Cov}(\sigma_x\cdot\sigma_y,s_f)\ge0$ for $f\in P_j$.

In (2) the paths $P_i$ and $P_j$ can have any lengths. Part (1) is not new: it is Tomar's Remark 3.1 applied to theta graphs. It is included, with a written-out proof, for completeness. The class includes the complete bipartite graphs $K_{2,m}$ and $K_{2,m}$ plus the edge $xy$. In $K_{2,m}$ with $m\ge3$, it covers two edges at a common terminal, which is outside Tomar's Theorem 3.2 for $N\ge5$, and two disjoint edges, which do not form a 2-edge cut.

**Corollary 3 (nested networks).** Let $\mathcal B$ be the class of finite parallel bundles of single edges and two-edge paths. Let $G=H_1\parallel H_2\parallel R$ between terminals $x,y$, with $R\in\mathcal B$ (possibly empty). Suppose each $H_i$ is built from single edges by series compositions and by parallel compositions with networks in $\mathcal B$. Then $\mathrm{Cov}(s_e,s_f)\ge0$ for every $N\ge2$, every $e\in H_1$ and every $f\in H_2$, provided neither edge lies inside one of the attached $\mathcal B$-networks.

**Proposition 4 (failure of conditional monotonicity).** Take $N=3$ and the path $x-w-y$ with $J_{xw}=3$ and $J_{wy}=6$. Let $g(t)=E[\sigma_w\cdot\sigma_y\mid\sigma_x\cdot\sigma_y=t]$. Then $g'(-1)\in[-0.06475589794057496,\,-0.06475589794057495]<0$, an interval-certified bound.

So the conditional bond energy across a two-vertex separator is not always monotone in the separator dot product. The covariance $\mathrm{Cov}(s_e,s_f)$ across the separator equals $\mathrm{Cov}_t\big(E[s_e|t],E[s_f|t]\big)$. Chebyshev's inequality through monotone conditional means is therefore not a valid general route to the inequality. In the theta graph that contains this path, Theorem 2 still gives a nonnegative covariance.

## 3. Proofs

### Proof of Lemma 1

Write $a=J_1\sigma_x+J_2\sigma_y$. Then $K_P=\int e^{w\cdot a}\,\omega(dw)=\Phi_N(|a|)$, where $\Phi_N(r)=E[e^{rw_1}]$ and $w$ is uniform on $S^{N-1}$. The odd moments of $w_1$ vanish, and

$$E[w_1^{2m}]=\frac{(2m-1)!!}{N(N+2)\cdots(N+2m-2)}=\frac{(1/2)_m}{(N/2)_m}.$$

Since $(2m)!=4^m m!(1/2)_m$,

$$\Phi_N(r)=\sum_m\frac{r^{2m}}{4^m m!(N/2)_m}={}_0F_1(;N/2;r^2/4),$$

with $|a|^2=A+Bt$.

DLMF 10.21.15 gives, for $\nu\ge0$,

$$J_\nu(z)=\frac{(z/2)^\nu}{\Gamma(\nu+1)}\prod_{k}\big(1-z^2/j_{\nu,k}^2\big).$$

The series definition also gives $\Gamma(\nu+1)(z/2)^{-\nu}J_\nu(z)={}_0F_1(;\nu+1;-z^2/4)$. Hence ${}_0F_1(;\nu+1;u/4)=\prod_k(1+u/j_{\nu,k}^2)$ for complex $u$, with $\nu=\lambda\ge0$. Both sides are entire in $u$, the product converges absolutely because $j_{\nu,k}\sim k\pi$, and they agree for $u=-z^2$.

Put $u=A+Bt$. If $B>0$, each factor equals

$$(1+A/j_k^2)\big(1+t/\zeta_k\big),\qquad \zeta_k=(j_k^2+A)/B\ge A/B\ge1,$$

where $A\ge B$ is the AM–GM inequality. Also $\sum1/\zeta_k\le B\sum j_k^{-2}<\infty$ and $C=\prod(1+A/j_k^2)={}_0F_1(;N/2;A/4)>0$. Thus $K_P\in\mathcal K$ with $\sigma=0$. If $B=0$, $K_P$ is a positive constant. ∎

The script `v1_twopath.py` checks Lemma 1 independently for $N=3,\dots,11$. The closed form equals the Gegenbauer series $\sum_a d_ak_a(J_1)k_a(J_2)\tilde C_a(t)$ to a relative error of $2.6\times10^{-37}$. The first five predicted zeros make $|K|<10^{-40}$, and all of them are $\le-1$.

### Proof of Theorem 2

**(2), different branches.** By continuity of the covariance in $J$ we may take $J_e,J_f>0$. This applies [T, Lemma 4.2] with $H_1=P_i$, $H_2=P_j$ and $R$ the bundle of the remaining paths. The identity behind it is

$$Z=\int K_{P_i}K_{P_j}K_R\,d\mu_N=\sum_{a,b}d_a\rho^{P_i}_a\,d_b\rho^{P_j}_b\int\tilde C_a\tilde C_bK_R\,d\mu_N .$$

Differentiating in $J_e$ and $J_f$ gives

$$\mathrm{Cov}(s_e,s_f)=\mathrm{Cov}_q\big(r_a(J_e),r_b(J_f)\big),\qquad q(a,b)\propto\sqrt{d_a}\rho^{P_i}_a\sqrt{d_b}\rho^{P_j}_b\,[K_R(X)]_{ab}.$$

The covariance identity is independent of the sign question. `v3_cov.py` checks it against a direct evaluation of $Z$ to about $10^{-50}$.

$K_R$ is a product of factors $e^{Jt}\in\mathcal K$ (single edges) and two-edge path kernels, which lie in $\mathcal K$ by Lemma 1. So $K_R\in\mathcal K$ by (K2), and $K_R(X)$ is totally nonnegative by (K1). If $k=2$, then $K_R=1$ and $K_R(X)=I$.

Multiplying rows and columns by the positive numbers $\sqrt{d_a}\rho_a$ preserves total nonnegativity. So $q\ge0$ is totally positive of order two on $\mathbb N^2$. In two coordinates this is the FKG lattice condition; apply it on finite truncations, then pass to the limit using the superexponential decay of $\rho_a$. Under $q$, any two nondecreasing functions have nonnegative covariance. By [T, Lemma 2.2], $a\mapsto r_a(J)$ is strictly increasing for every $N\ge2$, which proves (2).

**(1), same branch.** Let $e,f\in P_i$ with $J_e,J_f>0$. The other cases follow by continuity. Then $\{e,f\}$ is a 2-edge cut.

- One side $S_1$ is the subpath strictly between $e$ and $f$, or a single vertex if $e$ and $f$ are adjacent.
- The other side $S_2$ is the series composition of the end segment of $P_i$ from $e$ to $x$, the parallel bundle of the other paths, and the end segment from $y$ to $f$.

Integrating both sides gives two-terminal kernels $K_{S_1}=\sum_c d_c\alpha_c\tilde C_c$ and $K_{S_2}=\sum_c d_c\beta_c\tilde C_c$. Composing in series around the cycle $e,S_1,f,S_2$ with the projection identity [T, (2)] gives

$$Z=\sum_c d_c\,\alpha_c\beta_c\,k_c(J_e)k_c(J_f).$$

The coefficients are nonnegative:

- Series composition multiplies Gegenbauer coefficients, so it preserves nonnegativity.
- Parallel composition multiplies kernels, so it preserves nonnegative coefficients because Gegenbauer linearization coefficients are nonnegative for $\lambda\ge0$, as used in [T, Remark 3.1].
- For a single vertex, $\alpha_c=1$.

So $p(c)\propto d_c\alpha_c\beta_ck_c(J_e)k_c(J_f)$ is a probability law. By the same differentiation, $\mathrm{Cov}(s_e,s_f)=\mathrm{Cov}_p(r_c(J_e),r_c(J_f))$. Both functions increase in $c$ by [T, Lemma 2.2], so Chebyshev's sum inequality gives $\ge0$. This is [T, Lemma 2.4] specialised.

**(3), terminal pair.** Add the edge $xy$ with coupling $\varepsilon>0$ as a new path $P_0$ of length one, and treat $P_0$ as the marked branch containing $e$. Every path other than $P_0$ and $P_j$ has length at most 2 by hypothesis, so (2) applies to the enlarged theta graph. Letting $\varepsilon\downarrow0$ gives $\mathrm{Cov}(\sigma_x\cdot\sigma_y,s_f)\ge0$ by continuity [T, §1.1]. If a path of length at least 3 other than $P_j$ were present, the statement would need that kernel to lie in $\mathcal K$, which is not proved here for odd $N$. ∎

### Proof of Corollary 3

For $S\in\mathcal B$, $K_S(X)$ is totally nonnegative by Lemma 1, (K1) and (K2). By [T, Lemma 4.3], $(J_e,a)\mapsto\rho^{H_1}_a$ is then TP2, so $a\mapsto\partial_{J_e}\log\rho^{H_1}_a$ is nondecreasing. The same holds for $H_2$ and $f$. The weights $\rho^{H}_a$ are positive: series composition multiplies them, and parallel composition with $S$ mixes them through the nonnegative matrix $K_S(X)$. [T, Lemma 4.2] with $K_R(X)$ totally nonnegative then gives the claim for positive couplings.

Zero couplings follow by continuity of the covariance in $J$. Under positive approximating couplings the weights stay positive, because the diagonal of $K_S(X)$ is positive. ∎

### Proof of Proposition 4

Given $\sigma_x$ and $\sigma_y$, the spin $\sigma_w$ has the von Mises–Fisher law with parameter $a=J_1\sigma_x+J_2\sigma_y$. So

$$g(t)=R(|a|)\,\frac{a\cdot\sigma_y}{|a|},\qquad R(r)=\coth r-1/r\ \ (N=3),$$

with $|a|^2=A+Bt$ and $a\cdot\sigma_y=J_1t+J_2$. Differentiating,

$$g'(t)=R'(|a|)\frac{J_1J_2}{|a|}\,\frac{J_1t+J_2}{|a|}+R(|a|)\frac{J_1^2(J_1+J_2t)}{|a|^3}.$$

At $t=-1$ with $(J_1,J_2)=(3,6)$ we have $|a|=3$, so $g'(-1)=6R'(3)-R(3)$.

`v5_obstruction.py` evaluates this in 40-digit interval arithmetic:

- $R(3)\in[0.6716364899803558377598,\ \cdot]$
- $R'(3)\in[0.1011467653399634805117,\ \cdot]$
- $g'(-1)\in[-0.06475589794057495468957,\,-0.06475589794057495468956]$

Direct 2D quadrature of the conditional law reproduces $g$ to 15 digits at $t=-1,-0.99,-0.9,0,1$. For example, $g(-1)=0.671636\ldots>g(-0.9)=0.669301\ldots$. ∎

## 4. Exact counterexample screens (no counterexample)

The free moments $\langle\prod(\sigma_i\cdot\sigma_j)^{c_{ij}}\rangle_0$ are computed exactly by vertex elimination (`moments.py`). Abdesselam's coefficientwise inequalities CGKS2 [A, Conj. 1.1] are then checked exhaustively, within the stated degree ranges, on $K_4$. Zero couplings are allowed, so this covers every graph on at most 4 sites. In this section $n$ denotes the spin dimension $N$.

| Interactions | Range | n | Cases each | Negative |
|---|---|---|---|---|
| pair | $\lvert a\rvert,\lvert b\rvert,\lvert\gamma\rvert\le2$ | 3, 4 | 10 584 | 0 |
| pair | $\lvert a\rvert,\lvert b\rvert,\lvert\gamma\rvert\le3$ | 3, 5 | 292 824 | 0 |
| one multi-body row $v$, $\lvert v\rvert\le3$, $\gamma\le2$ | $\lvert a\rvert,\lvert b\rvert\le2$ | 3, 4 | 58 212 | 0 |

At non-integer dimension, the pair-interaction screen with all degrees at most 2 has negative coefficients only for $n<1$ (402 each at $n=1/4,1/2,3/4$) and none for $1\le n\le3$ in steps of $1/4$. This agrees with Abdesselam's suggestion that CGKS2 holds for real $N\ge1$.

A large-$n$ expansion with $J=\sqrt nK$ on $K_4$ gives $\mathrm{Cov}(s_{01}^p,s_{23}^q)$ at order $1/n$ as

$$\tfrac1n\,(K_{02}K_{13}+K_{03}K_{12})\,\mathrm{Cov}(X^p,X)\,\mathrm{Cov}(Y^q,Y)\ \ge0 .$$

In that expansion, the negative 4-cycle term of $\log\det$ is outweighed by twice as large a pair-of-triangles term. This is a heuristic leading-order computation, not a theorem.

## 5. Evidence beyond the theorem (numerical only, not proved)

At $N=3,5,8$, 34-term truncations of path kernels of length 3 and 4 show only real zeros, all $\le-1.33$ (`zeros3.py`). Their multiplication matrices pass 2×2-minor TP2 screens at 70 digits (`tp2mp.py`).

If every O(N) path kernel lies in $\mathcal K$ for odd $N$, Theorem 2(2) extends to all generalized theta graphs at every N. For $N=3$ this question is the Legendre analogue of [T, Lemma 4.6], which Tomar defers to a companion paper in preparation. By [T, Lemma 4.7] (dimension raising) and (K3), the $N=3$ case would imply every odd $N$.

## 6. Relation to prior work

- [T] proves the following:
  - cycles and cacti for every N (Thm 1.1);
  - 2-edge cuts (Thm 1.2(b), Remark 3.1);
  - edges at a common vertex for N = 3, 4 only (Thm 3.2);
  - generalized theta graphs and some outerplanar graphs for N = 4 (Thms 4.8, 4.10), with a one-line remark that the theta proof works for every even N;
  - graphs without a W4 minor for N = 3 (Thm 1.3).
- Theorem 2(2), Theorem 2(3) and Corollary 3 are new for odd N ≥ 5. For N = 3, theta graphs have no W4 minor and are covered by [T, Thm 1.3]. For even N they follow from [T, Thm 4.8] and the remark after it.
- Theorem 2(1) is [T, Remark 3.1].
- [T, Lemma 6.1] (reflection positivity, every N) is stated for grids. The same argument would give the symmetric subcase f = θe on K_{2,m} with reflection-invariant couplings, so the new content is the case of general couplings.
- The only new ingredient is Lemma 1. Everything else is Tomar's framework, used for general N as justified in §1.
- Filed Physics Commons issues on PC-621 cover different classes: #143 (tree skeletons with decorated edges, observations at skeleton vertices), #259 (powers across a 2-edge cut) and #371 (cacti with disjoint marked edges per cycle). None covers two edges on different branches of a theta graph with at least three branches.
- Herbst [H] proves the zero-coupling case. Abdesselam [A] states CGKS2. Neither addresses interacting theta graphs.

## References (all opened)

- [T] T. S. Tomar, *Positive correlation of bond energies in the O(3) and O(4) models*, version 3, Nov 2026, https://hexagonmath.org/pdf/2611.01234v1. The URL ends in "v1", but the file served there identifies itself as version 3 (hexagon:2611.01234v3).
- [A] A. Abdesselam, arXiv:2207.07603.
- [H] I. Herbst, arXiv:2209.11850.
- DLMF §10.21(iii), eq. 10.21.15, https://dlmf.nist.gov/10.21.
