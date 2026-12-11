# Identifying switching defects from one lag of synchronized resistance data

**PC-485 · model-conditional partial result · 3 December 2026**

At a fixed operating point, two synchronized resistance vectors separated by a known time have a joint population distribution. Under the model below this distribution determines the count, vector jump and two directed transition rates of every visible binary defect. Coincident rates, identical defects and collisions of observable levels are allowed. Which physical degrees of freedom cause the noise in a metal film, or account for agreement across materials, remains open. The founding catalog assigns this problem to expert review. [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-485) · [Founding catalog, record PC-000485](https://openrsi.foundation/openrsi-physics/data/commons_founding.json)

## 1. Observations and conclusions

In calibrated synchronous channels, suppose the instantaneous readout is

$$
Y(t)=b+\sum_{i=1}^n d_i B_i(t)+G(t).
$$

Here $n$ is finite, $b$ is constant and every vector $d_i\in\mathbb R^d$ is nonzero in at least one measured channel. The $B_i$ are mutually independent stationary, time-homogeneous binary continuous-time Markov chains. Write $\alpha_i,\beta_i\in(0,\infty)$ for the respective $0\to1$ and $1\to0$ rates. Put $\lambda_i=\alpha_i+\beta_i$, $p_i=\alpha_i/\lambda_i$, $w_i=p_i(1-p_i)$ and $z_i=\exp(-h\lambda_i)$. The lag $0<h<\infty$ is known in physical units. The stationary Gaussian vector process $G$ is independent of the entire family of chains. Its covariance may be colored, cross-correlated, unknown or singular. Its constant mean is absorbed into $b$.

The input law $J$ is that of the ordered pair $(Y(0),Y(h))$, including the pairing of the channel coordinates at both times. A cumulant of order $q$ below is a population joint cumulant of $q$ scalar coordinates or linear projections. Coordinates and time arguments may repeat. State reversal of bit $i$ exchanges $\alpha_i,\beta_i$, changes $d_i$ to $-d_i$ and adds the original $d_i$ to $b$. All parameter identifications are up to these independent reversals and permutation.

| Visible family | Sufficient information | Worst-case obstruction |
|---|---|---|
| Any finite $n\ge0$, including one-channel observations | Full $J$ at one lag | A snapshot alone contains no absolute rate scale |
| Exactly two nonparallel jumps in two channels, arbitrary occupancies, rates allowed to differ | Cumulants of $J$ through order four | Even with strictly unequal rates in each model, all observations through order three at every choice of times can agree |
| Symmetric switches of one unknown common rate, $1\le n\le m$, planar span, known $m\ge2$ | Cumulants of $J$ through $2m$ | All orders through $2m-1$ can agree at every choice of times |
| Same, $m\ge1$, collinearity allowed, unknown Gaussian covariance | Cumulants of $J$ through $2m+2$ | Even within a single line, all orders through $2m+1$ can agree at every choice of times |

The upper bounds also determine the Gaussian covariance **at the two observed endpoints**. The background covariance at unsampled lags remains free.

## 2. Recovering every factor from the full pair law

**Separate the Gaussian.** Write $\Sigma$ for the $2d\times2d$ covariance of the Gaussian pair. For any $v\in\mathbb R^{2d}$ the projected non-Gaussian pair, including the offset, lies in a bounded interval $[a_v,b_v]$. At $t>0$ its log moment generating function is between $ta_v$ and $tb_v$. Independence gives

$$
 v^\top\Sigma v=\lim_{t\to\infty}\frac{2}{t^2}\log\int e^{t v^\top y}\,dJ(y).
$$

Polarization determines $\Sigma$. Multiplying the pair characteristic function by $\exp(\xi^\top\Sigma\xi/2)$ recovers the characteristic function of the finite discrete part, hence all its atoms and masses. The Gaussian characteristic function is positive even for a singular covariance. Gaussian mixture identification has a classical precedent in Yakowitz and Spragins. [Yakowitz and Spragins](https://doi.org/10.1214/aoms/1177698520)

**Encode the observed support.** Let $S$ be the finite one-time support of the recovered discrete law, common to both endpoints. Choose a linear functional $\ell$ distinct on distinct members of $S$. All bit configurations have positive mass, so each jump is a difference of elements of $S$. Reverse each bit as needed to obtain $\ell(d_i)>0$. The unique minimum $b_*$ of $S$ is the all-off position. The centered set $E=S-b_*$ contains zero, every oriented jump and every partial subset sum. For $n=0$ it consists of zero alone.

We can represent just these finitely many points by strictly increasing nonnegative integers in their $\ell$-order. To see this, take one unknown $L_s$ per $s\in E$. Impose $L_0=0$ and $L_s+L_t=L_{s+t}$ whenever all three points belong to $E$, including $s=t$. The remaining conditions are strict ordering inequalities. The integer linear equations have a rational basis of solutions, and $L_s=\ell(s)$ is a real solution in the relatively open ordering cone. Approximate its basis coefficients by rationals inside that cone and clear denominators. A subset's successive partial sums belong to $E$, so its final label is the sum of its constituent jump labels. The construction is valid for arbitrary real jump coordinates, including incommensurate jumps and coincident subset sums. Finite additive embeddings have a classical treatment via Freiman isomorphisms. [Tao, lecture 1, Lemma 2.4](https://www.math.cmu.edu/~af1p/Teaching/AdditiveCombinatorics/Tao.pdf#page=5)

**Factor the observed pair.** Place the mass of $(b_*+s,b_*+t)$ at $x^{L_s}y^{L_t}$ in a bivariate polynomial. For one bit the conditional transition is $P_h(a,b)=z\,\mathbf1_{a=b}+(1-z)\pi_b$ with $\pi=(1-p,p)$. Its factor at $k=L_d>0$ therefore has form

$$
 F=(A+B x^k)+(C+D x^k)y^k,\quad B=C=w(1-z),\quad
 A=1-p-B,\quad D=p-B.
$$

The four cells are strictly positive and sum to one. Their determinant is $AD-BC=wz>0$. Independence multiplies the factors. Coefficients of the product sum over every latent path contributing the same observed pair, precisely the marginalization in $J$.

Each $F$ is irreducible in $\mathbb C[x,y]$, including for $k>1$. A root $\xi$ of $A+Bx^k$ is nonzero and simple. At that root $C+D\xi^k=(BC-AD)/B\ne0$. Thus the two coefficient polynomials are coprime. Viewed in $y$, the polynomial satisfies Eisenstein's criterion at the prime $x-\xi$ of $\mathbb C[x]$ because all intermediate coefficients are zero, the leading coefficient survives and the constant coefficient has a simple zero. Primitivity and Gauss's lemma give the assertion.

Unique factorization now recovers each factor with multiplicity, up to a nonzero scalar. Normalize its four cells to sum to one. Lift $k$ through the injective label map to the **observed physical vector** $d$. The cells give

$$
p=B+D,\qquad z=\frac{AD-BC}{p(1-p)},\qquad
(\alpha,\beta)=-\frac{\log z}{h}(p,1-p).
$$

This proves uniqueness for every model in the stated family. Translation by the common $b_*$ fixes the offset in the chosen orientation. For example, the exact executable recovers six scalar defects on $\mathbb Z+\sqrt5\,\mathbb Z$ from 484 observed pairs formed by 4,096 latent pairs. Two factors agree in every parameter and another shares their jump but has a different rate. No separation of rates, jumps or levels enters the proof.

**Pair compatibility.** To test a proposed pair law, require finite real-direction MGFs and require their limits above to define $\Sigma=\left(\begin{smallmatrix}V&C\\C^\top&V\end{smallmatrix}\right)\succeq0$. Require the deconvolution to be a finite positive probability law with equal endpoint supports. Apply the construction, require normalized four-corner factors as above with $0<z<1$, and convolve the recovered factors *in physical coordinates* using the same offset at both endpoints. Require equality of the full mass tables. Recomposition prevents an incidental integer-label identity from accepting a spurious physical relation. The empty product is permitted.

These conditions are sufficient even for a nonsymmetric lag block $C$. Factor $\Sigma$ as a real Gram matrix with top and bottom row blocks $U,W$. Equality $UU^\top=WW^\top$ extends the isometry between the corresponding row spans to an orthogonal matrix $O$ with $W=UO$. If necessary add a zero column to $U,W$ and append $-1$ to $O$ so its determinant is positive. A proper real orthogonal matrix has a real skew-symmetric logarithm $A$ by its rotation-block form. For a standard normal column $Z$, the process $Ue^{tA/h}Z$ is stationary by rotational invariance and has endpoint maps $U,W$. Zero covariance admits the zero process. Independently add the decoded stationary bits and common offset to realize the given pair. Section 5 gives a stationary non-Markov process with the same pair as a Markov switcher.

## 3. Two nonparallel defects using only cumulants through four

Let $U_t=u^\top Y(t)$ and write $K_{ij}$ for the joint cumulant with $i$ early and $j$ late arguments. One centered projected bit $X=c(B-p)$ has variance $v=c^2w$ and satisfies $X^2=v+tX$, where $t=c(1-2p)$. From $E[X_h\mid X_0]=zX_0$ we get

$$
 K_{30}=vt,\quad K_{21}=zvt,\quad K_{40}=v(t^2-2v),\quad
 K_{31}=zK_{40},\quad K_{22}=zvt^2-2z^2v^2 .
$$

For example $E[X_0^2X_h^2]=v^2+t^2zv$ by the square identity, and the three covariance pairings subtract $v^2+2z^2v^2$. Independence sums these single-source cumulants. All Gaussian contributions above second order vanish.

**Denis Titov's central-gap contrast** with middle gap and full span both $h$ therefore gives the homogeneous quartic

$$
 D(u)=\tfrac12(K_{22}-K_{31})=\sum_{i=1}^2\gamma_i(d_i^\top u)^4,
 \qquad \gamma_i=w_i^2 z_i(1-z_i)>0.
$$

Titov uses a family of scalar lags to identify the distinct relaxation rates and aggregate repeated-rate coefficients. His fourth-order compatibility conditions include the minimum multiplicity at specified per-rate variance. He also supplies a three-level example for which the spectrum agrees and the fourth-order test separates the models. We use his positive weights here to recover two vector directions at a single lag. [Issue #149](https://github.com/OpenRSI-Foundation/physics-commons/issues/149) · [Titov's pinned derivation](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/1d84e56e9855bd0f0316750bf0c680f184c37f6f/pc-485/README.md)

Five evaluations $u=(1,s)$ recover the quartic by interpolation. Its Hessian is the sum of two matrices $12\gamma_i(d_i^\top u)^2 d_i d_i^\top$. Taking the determinant gives

$$
 \det\nabla^2D=144\gamma_1\gamma_2\det[d_1,d_2]^2(d_1^\top u)^2(d_2^\top u)^2.
$$

The coefficient vectors of the two distinct linear factors give the two jump lines, including a vertical line. Choose representatives $e_i$ and dual probes $u_i$ with $u_i^\top e_j=\delta_{ij}$. In probe $i$ there is a single bit. Orient $d_i=c_i e_i$ so $c_i>0$. Use

$$
 z_i=\begin{cases}K_{21}/K_{30}&K_{30}\ne0,\\ K_{31}/K_{40}&K_{30}=0,\end{cases}
 \qquad v_i=\sqrt{\frac{D(u_i)}{z_i(1-z_i)}},\quad t_i=K_{30}/v_i .
$$

Since $t_i^2+4v_i=c_i^2$, this yields $c_i$, $p_i=(1-t_i/c_i)/2$ and the two directed rates in §2. At $K_{30}=0$ the bit is symmetric and $K_{40}=-c_i^4/8\ne0$. At $K_{40}=0$ the identity $K_{40}=c_i^4w_i(1-6w_i)$ gives $w_i=1/6$ and $K_{30}\ne0$. Subtract $\sum p_i d_i$ from the mean to recover $b$, and subtract $\sum_i w_i d_id_i^\top$ and $\sum_i z_iw_i d_id_i^\top$ from the two measured covariance blocks to recover $V,C$.

| Dual probe in the exact fixture | $K_{30}$ | $K_{40}$ | Recovered $(d_i,p_i,z_i)$ |
|---|---:|---:|---|
| $(1,0)$ | $-4\sqrt3/9$ | $0$ | $((2,-2),(3+\sqrt3)/6,3/5)$ |
| $(1,1)$ | $0$ | $-81/8$ | $((0,3),1/2,1/4)$ |

Both zero-cumulant branches occur in one noisy observed pair with unequal rates. At the unused lag $2h$ and unused probe $(2,-3)$ the recovered parameters predict $D_{2h}=360559/4096$, matching a fresh population calculation. Higher-order identification of mixing directions has precedents in cumulant tensor decomposition. [De Lathauwer, Castaing and Cardoso](https://ftp.esat.kuleuven.be/pub/stadius/delathauwer/reports/ldl-06-38.pdf)

**Sharpness.** Give two independent symmetric unit sign paths the two coordinate directions and rates $\lambda\ne\mu$. Interchange their rates in a second model. In each model add independent unit-variance Gaussian Ornstein–Uhlenbeck noise on each axis with the other axis's bit rate. Both covariance functions are $(e^{-\lambda|\tau|}+e^{-\mu|\tau|})I_2$. All means and third-order cumulants vanish. The models attach different rates to the same physical axes. The first-axis one-late fourth cumulant is $-2e^{-\lambda h}$ or $-2e^{-\mu h}$. Hence order four is necessary in the worst case even if all times are available below that order.

**What synchrony adds.** With independent identically distributed symmetric sign paths, take sign-amplitude columns $(3,1),(1,2)$ in A and $(3,2),(1,-1)$ in B. These are half-jumps. Each channel sees the same multiset of absolute amplitudes, hence has the same entire scalar process law by exchangeability and sign symmetry. Both covariance functions equal $e^{-\lambda|\tau|}\left(\begin{smallmatrix}10&5\\5&5\end{smallmatrix}\right)$, giving equal cross-spectral matrices. The simultaneous fourth cumulant is $-2\sum_i a_{ix}^3a_{iy}$. It is $-2(27+2)=-58$ in A and $-2(54-1)=-106$ in B. Adding the same independent Gaussian preserves these comparisons. Common independent fluctuators with a broad range of rates can be added to both ensembles, preserving the difference of 48.

## 4. Sharp cumulant orders with a known cap

Suppose $1\le n\le m$ for known integer $m$, every occupancy is $1/2$, and all defects share an unknown total rate $\lambda>0$. Write $S_i=2B_i-1$ and $a_i=d_i/2$ for the sign and its amplitude. The equal-time even cumulants $c_{2k}$ of a unit sign are all nonzero. Indeed the derivative of its log MGF is $\tanh t$. The differential equation $f'=1-f^2$, $f(0)=0$, gives strictly alternating nonzero odd Taylor coefficients by induction. In particular $c_2=1,c_4=-2,c_6=16$. Higher Gaussian cumulants vanish, so the observed directional cumulant divided by $c_{2k}$ gives

$$
 P_k(u)=\sum_i(u^\top a_i)^{2k},\qquad k\ge2 .
$$

Each binary form $P_k$ is fixed by $2k+1$ distinct evaluations at $(1,s)$. For any probe with signal, §3 gives $K_{31}/K_{40}=e^{-h\lambda}$, since the common rate factors out and $K_{40}=-2P_2(u)<0$. This recovers the rate at the same lag as the other observations.

**Consecutive powers lemma.** A length-$L$ list of nonnegative numbers, including repeats and zeros, is determined up to order by the $L$ power sums with exponents $s,s+1,\ldots,s+L-1$, for any integer $s\ge1$. Here is a proof of the version needed. Compare two lists and set $D(t)=\#\{x_i>t\}-\#\{y_i>t\}$. This integer step function starts and ends at zero on the full real line and has total variation at most $2L$. A sequence of $b$ alternating nonzero sign runs costs variation at least $1+2(b-1)+1=2b$. If the lists differ, $D$ differs from zero on a positive-length interval of $t>0$. Put one simple polynomial root at each switch between opposite-sign runs, choosing a point in the intervening zero interval if necessary. Orient the resulting polynomial $Q$ to agree with $D$ on the first run. Its degree is at most $L-1$ and $\int_0^\infty Q(t)t^{s-1}D(t)\,dt>0$. Equality of the given power sums makes this integral zero, since for each exponent $j>0$ the sum difference is $j\int_0^\infty t^{j-1}D(t)\,dt$. This proves the lemma. Melánová, Sturmfels and Winter prove uniqueness for any $L$ distinct positive integer exponents. [Recovery from power sums, Proposition 24](https://arxiv.org/pdf/2106.13981)

**Upper bound allowing collinearity.** Pad the amplitudes with zero vectors to length $m$. For each $u$, the lemma and $P_2,\ldots,P_{m+1}$ determine the multiset of $(u^\top a_i)^2$. Consequently they determine $\prod_i[v-(u^\top a_i)^2]$ as a polynomial in $u_x,u_y,v$. Its monic linear-in-$v$ factors recover the squared forms globally by unique factorization, including multiplicities at crossings of projected roots. A nonzero squared real linear form determines its coefficient vector up to sign. Discarding padded zeros gives $n$. This uses order $2m+2$.

**Upper bound when the amplitudes span the plane.** Let $r\ge2$ be the number of distinct occupied lines. Divide the coefficient of $u_x^{2m-j}u_y^j$ in $P_m$ by $\binom{2m}{j}$ to get $h_j$. The Hankel matrix $H=(h_{j+k})_{0\le j,k\le m}$ is a sum of outer squares of the columns $(a_x^m,a_x^{m-1}a_y,\ldots,a_y^m)^\top$. A degree-$m$ homogeneous polynomial has its coefficient vector in the kernel precisely when it vanishes at every occupied line. Each such line imposes divisibility by its linear vanishing factor, including $x$ for a vertical line. Thus the kernel consists of their product times every degree-$(m-r)$ homogeneous form. Their common divisor gives that product once per direction, even for $r=m$. This determines $r$ and the lines from $P_m$.

Fix an oriented representative $e_j$ on each recovered line. At most $L=m-r+1$ amplitudes $c_i e_j$ belong to one line. To isolate that line in $P_k$, apply one directional derivative along $e_\ell^\perp=(-e_{\ell y},e_{\ell x})$ for each other line $\ell$. The factors commute and they kill all other terms. The survivor is

$$
 (2k)_{r-1}\!\left(\prod_{\ell\ne j}\det(e_\ell,e_j)\right)
 (e_j^\top u)^{2k-r+1}\sum_{i\,\mathrm{on}\,j}(c_i^2)^k .
$$

The falling factorial is nonzero for $2k\ge r-1$, as are the determinants. Evaluate with $e_j^\top u\ne0$ and divide by the known multiplier. The indices $k=r,\ldots,m$ give $L$ consecutive powers above the Gaussian order. Pad each line to length $L$ and apply the lemma to recover every positive $c_i^2$. This gives all jumps and multiplicities through order $2m$.

**Lower bounds at arbitrary times.** For any probes $u_j$ and times $t_j$, the bit contribution to the order-$q$ joint cumulant is

$$
 \kappa(S(t_1),\ldots,S(t_q))\sum_i\prod_{j=1}^q(u_j^\top a_i)
$$

by independence and identical sign dynamics. Odd orders vanish by joint sign symmetry. At even order $q=2k$, polarization of $P_k$ gives the spatial tensor in this display. This proves that matching the spatial tensors matches the corresponding bit cumulants at *every* time arrangement.

For the planar lower bound take $m$ unit vectors at angles $j\pi/m$, $0\le j<m$, and rotate the entire set by $\pi/(2m)$ in a second model. Both span for $m\ge2$ and the sets of lines differ. With unit probe at angle $\phi$, expand $\cos^{2k}\theta=2^{-2k}\sum_{j=0}^{2k}\binom{2k}{j}e^{2i(k-j)\theta}$. Summing the $m$ directions kills every harmonic with $k-j$ not divisible by $m$. For $k<m$ only the constant survives, which is rotation invariant. At $k=m$ the two highest harmonics survive and change sign under rotation. The difference of the two $P_m$ is $4m\cos(2m\phi)/4^m$. Thus with zero Gaussian noise the two ensembles agree through order $2m-1$ at all times, yet differ at order $2m$.

For the collinear lower bound take distinct positive squared amplitudes $x_1,\ldots,x_m$ on a single unit line. Set $s_j=\sum_i x_i^j$. The Jacobian determinant of $(s_1,\ldots,s_m)$ is $m!\prod_{i<j}(x_j-x_i)\ne0$. The inverse function theorem permits a small nonzero change in $s_1$, holding $s_2,\ldots,s_m$ fixed and the $x_i$ distinct and positive. Replacing the first Jacobian row by that of $s_{m+1}$ gives

$$
 \left.\frac{\partial s_{m+1}}{\partial s_1}\right|_{s_2,\ldots,s_m}
 =(-1)^{m-1}(m+1)\prod_i x_i\ne0 .
$$

Moving the replacement row to the end contributes the sign, and factoring $x_i$ from each column leaves the Vandermonde determinant. Thus a sufficiently small change alters $s_{m+1}$. For both models choose the same bit rate and mean, and choose independent stationary OU noise with covariance $(C-s_1)e^{-\lambda|\tau|}$ on that line, for one $C$ exceeding both first sums. This makes every covariance agree. The temporal identity matches all remaining cumulants through order $2m+1$ at every choice of times. At order $2m+2$ the equal-time cumulants differ. This covers $m=1$ with an empty list of fixed sums. At $m=2$, examples $(1,8)$ and $(4,7)$ of squared amplitudes, with Gaussian variances 3 and 1, give the common $K_2=12,\ K_4=-130$ and $K_6=8208,\ 6512$, respectively.

These examples prove both bounds are sharp and rule out a fixed finite-order guarantee when the finite count is unbounded. If the Gaussian covariance at both required lags is calibrated, the arbitrary-geometry upper bound uses $P_1,\ldots,P_m$, hence $2m$. The planar lower example still applies. At $m=1$ the calibrated covariance ratio at $h$ and zero determines the rate, and order one carries only a mean.

## 5. Physical interpretation and finite records

**An exact multilevel mimic.** Give $n\ge2$ bits the same jump $d$ and the same directed rates $\alpha,\beta$. From any bit configuration with $k$ ones the total rates to counts $k+1$ and $k-1$ are $(n-k)\alpha$ and $k\beta$. They depend only on the count, so it is a Markov birth–death chain. Equivalently, the count indicator matrix $H_{s,k}=\mathbf1_{\{|s|=k\}}$ satisfies $Q_{\rm bits}H=HQ_{\rm count}$. The same intertwining holds for the transition semigroups by exponentiation. Starting at the binomial law with parameter $p$ gives the stationary count process. A single $(n+1)$-level object with that generator, initialization and readout $b+kd$ yields the same joint laws at all times and contacts. Adding the same independent Gaussian noise preserves equality. Identical binary channel aggregation and inference have precedents in Pulford, Kennedy and Chung. Laura Jula Vanegas and coauthors studied inversion for count-lumped vector-norm-dependent chains, with an additional restriction in their even-dimensional result. [Pulford, Kennedy and Chung](https://doi.org/10.1016/0165-1684%2894%2900154-R) · [Jula Vanegas et al., Theorem 2.23](https://arxiv.org/pdf/2103.06071)

**A second lag can refute the dynamics.** Take a sign square wave of period $12h$, with six units $h$ at each sign and a uniform random phase. At $h$ its mismatch probability is $1/6$ and its correlation is $2/3$. Balanced signs give exactly the symmetric Markov pair table with $z=2/3$. At $2h$ the square-wave correlation is $1/3$ and the Markov prediction is $4/9$. A fit at a single lag tests existence of a matching model. It does not establish the Markov property of the source. A zero projected jump, a frozen state, unknown timing, nonindependent dynamics, non-Gaussian background or a measurement filter can change the identification problem. Filtering matters even for one switcher. [Singh et al.](https://arxiv.org/abs/1804.03956)

**A finite-sample limit with exact numbers.** Suppose 10,000 independent experiments each return a noiseless stationary pair of unit signs at lag $h$. Compare equal-prior hypotheses $z=10^{-6}$ and $z'=10^{-12}$, whose rates differ by a factor of two. Each matching cell has mass $(1+z)/4$ and each mismatching cell $(1-z)/4$. The single-pair chi-squared divergence in the direction from $z$ to $z'$ is $q=(z-z')^2/(1-z'^2)$. Independence gives $\chi^2_N=(1+q)^N-1\le Nq/(1-Nq)<10^{-8}$, by the binomial series bound for $Nq<1$. Cauchy–Schwarz gives total variation at most $\sqrt{\chi^2_N}/2$. The optimal equal-prior error $(1-\mathrm{TV})/2$ is therefore **greater than $19999/40000=49.9975\%$**. Adding identical independent readout noise contracts total variation. Overlapping pairs in one trace have a different sampling law.

Count recovery also has no uniform finite-record guarantee in this class. At a fixed finite set of times take positive-definite Gaussian readout covariance and add an independent bit with jump $\varepsilon d$. Conditional on its path, its contribution translates the record density by $O(\varepsilon)$. Translations are continuous in $L^1$ for the Gaussian density and its finite mixtures. Averaging over the bit paths gives total variation tending to zero as $\varepsilon\to0$, despite the extra visible source at every $\varepsilon>0$. Near-parallel jumps make the two dual probes poorly conditioned. Small occupation probabilities, rare transitions and almost independent endpoints also make the contrast hard to estimate. Estimating a deconvolution, determining integer relations from noisy levels and calibrating a detector all require information beyond the population law. Stationarity alone need not imply ergodicity.

**Connection to the catalog question.** In probe $u$, one bit contributes the two-sided angular-frequency spectrum $2w_i(u^\top d_i)^2\lambda_i/(\lambda_i^2+\omega^2)$, the Fourier transform of its exponential covariance. A variance density $c$ per unit $\log\lambda$ on $[\lambda_{\min},\lambda_{\max}]$ gives

$$
 \frac{2c}{|\omega|}\left[\arctan\frac{\lambda_{\max}}{|\omega|}
                   -\arctan\frac{\lambda_{\min}}{|\omega|}\right].
$$

This has an inverse-frequency band for $\lambda_{\min}\ll|\omega|\ll\lambda_{\max}$. Dutta and Horn discuss the broad range of physical explanations for low-frequency noise. De Los Rios and Zhang give a dissipative self-organized-critical model with inverse-frequency behavior. Scofield, Mantese and Webb provide material-specific evidence implicating extrinsic defects or impurities in their deposited metal films. The contrast and the mimic here explain respectively how synchronized data can distinguish some statistical models and why even perfect electrical observations may leave the microscopic mechanism ambiguous. No material data or detector calibrations enter this submission. Identifying the fluctuators in a given conductor, or showing a common origin across conductors, remains unresolved. [Dutta and Horn](https://journals.aps.org/rmp/abstract/10.1103/RevModPhys.53.497) · [De Los Rios and Zhang](https://arxiv.org/abs/cond-mat/9808343) · [Scofield, Mantese and Webb](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.32.736)

## 6. What the executable checks

The general results above are written proofs. The [verifier](verify.py) exercises their algebra on exact finite inputs. In addition to the six-source collision, two zero-cumulant branches, mixed contrast, sharp-order examples and finite-record bounds, it recovers a singular Gaussian covariance and 36 discrete endpoint masses from exact MGF evaluations. That *fixture* uses integral levels, a known bound on the common mass denominator, an integer covariance in units of $2/\log 2$ and a separating first coordinate. On these inputs, 2-adic valuations separate the Gaussian quadratic term, followed by Hankel and Vandermonde inversion for the discrete law. The population proof in §2 uses no such arithmetic assumptions. The code factors rational polynomials in its finite fixtures. The proof establishes absolute irreducibility for all model parameters.

For the planar bound the code includes a vertical line, duplicate amplitudes, a count below cap, and a saturated three-line example. It checks the planar lower-bound gap for caps 1 through 10 and uses rational isolating intervals for the collinear perturbation at caps 1 through 7. The all-cap and all-time assertions follow from §4. It also checks the count-generator identity for four bits. A local pass records these checks. The public index assigns PC-485 no official checking program. [Full local output](../check_output.txt) · [Public repository index](https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/main/problems/index.json)

Two further precedents delimit the scope of the factorization argument. Glaudo and Kravitz study which multisets share their static subset-sum multiset. Al-Najjar and Uhlig use product-polynomial identification for aggregate categorical counts. In §2 the observable retains the two endpoint sums, and positive transition determinant supplies a four-corner irreducible even at colliding levels. This comparison describes the observables and assumptions of the works cited. Priority for the combined result has not been established. [Glaudo and Kravitz](https://arxiv.org/pdf/2305.11062) · [Al-Najjar and Uhlig](https://bfi.uchicago.edu/wp-content/uploads/2026/01/BFI_WP_2026-15.pdf)
