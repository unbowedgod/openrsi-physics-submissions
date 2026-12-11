# Single-mode stability on a four-row topological edge laser

**Partial result for PC-430.** The designated traveling wave has two subcritical Hopf boundaries at perimeter four. Slowing the bare carriers destabilizes it at fixed normalized pump and stabilizes it at fixed absolute pump. A competing momentum undergoes the first linear instability of the vacuum. Both waves are locally stable at the common operating point. Stability throughout this document is orbital stability modulo a uniform optical phase.

At the common point $\rho=S=1/2$, the designated wave is stable at precisely $L=4,8$ among positive multiples of four. At $L=12$ only the $q=\pm5\pi/6$ pair grows. At every compatible $L\ge16$ the fundamental grows. For every fixed pair $\rho,S>0$ on the same width-four branch, the fundamental grows at all sufficiently large compatible perimeters. A phase-only diffusion coefficient can be certified at a stable finite perimeter. The nonlinear emitted-field linewidth, coherence-time scaling and static-disorder response remain open.

## Model and the full site derivative

We use the time-domain field and carrier equations of Loirette-Pelous, Amelio, Seclì and Carusotto. Take one circulation sector of their clean Harper–Hofstadter laser, with open rows $y=1,\ldots,4$, periodic $x\bmod L$, flux $1/4$, and a pump $P$ on each site of row 1. Length is in lattice spacings and rates are in units of the angular hopping $J$. For $e^{ikx-i\omega t}$, forward and backward $x$-hops have phases $e^{-i\pi y/2},e^{i\pi y/2}$. Thus $H_{yy}(k)=-2\cos(k-\pi y/2)$ and $H_{y,y+1}=H_{y+1,y}=-1$. The main time-domain equations are

$$
 i\dot\psi_{xy}=(H\psi)_{xy}+
 \left[g|\psi_{xy}|^2+g_R N_{xy}+\tfrac i2(RN_{xy}-\gamma)\right]\psi_{xy},
 \qquad
 \dot N_{xy}=P\delta_{y1}-(\rho+R|\psi_{xy}|^2)N_{xy}.
$$

Time is measured in $J^{-1}$, with $J=1$ in every matrix below. Here $R=1,\ g=0,\ \gamma=1/2$ and $\rho=\gamma_R/J>0$. The carrier index shift $g_R$ is finite. We retain all carriers. At a rotating wave $(\psi^0_y,N^0_y)$, let $u_y$ be the unscaled optical perturbation at $+q$, $w_y$ the conjugate perturbation from $-q$, and $h_y$ the unscaled density perturbation. Before setting $g=0$, direct differentiation gives

$$
\begin{aligned}
 i\dot u={}&[H(k_0+q)-\omega+2g|\psi^0|^2+g_RN^0+i(RN^0-\gamma)/2]u\\
            &+g(\psi^0)^2w+(g_R+iR/2)\psi^0 h,\\
 \dot h={}&-(\rho+R|\psi^0|^2)h-RN^0(\overline{\psi^0}u+\psi^0 w).
\end{aligned}
$$

Local coefficients multiply sitewise. The $w$ equation is the conjugate evolution from the opposite sideband. Using the paper's time dependence $e^{-i\omega_{\rm Bog}t}$ gives $-iRN^0$ multiplying the optical forcing in the equation for $\omega_{\rm Bog}h$. The typeset arXiv Eq. (A.6) prints $i(RN^0-\gamma)$, $g_R+iR$, and $-RN^0$ in these three places. The journal version prints the same choices in (B2)–(B3). Our coefficients follow Eqs. (3)–(4). Eq. (8) also uses the opposite momentum label in its cosine from direct insertion of $e^{ikx}$ into Eq. (3). This comparison concerns the printed equations. [Governing study, Eqs. (1), (3), (4), (8), (A.5)–(A.6)](https://arxiv.org/pdf/2101.11737) · [Published version, Appendix B](https://matteosecli.com/assets/documents/papers/PhysRevA.104.053516.pdf)

### An exact edge wave

Set $k_0=\pi/2,\ \omega=-9/4,\ \ell=\gamma/2=1/4,\ e=(1,0,0,0)^T,\ \Pi=ee^T$. Compute the resolvent column $d=[(\omega+i\ell)I-H(k_0)]^{-1}e$. Setting $a=d/d_1,\ \chi=1/d_1=v+ib$ gives

$$
 a=\left(1,\frac{76274+10370i}{154529},\frac{480+104i}{3769},
                      \frac{8432+2832i}{154529}\right)^T,\qquad
 \chi=\frac{150567+196009i}{618116}.
$$

With $N_0=2b=196009/309058,\ g_R=v/N_0=150567/392018$, choose $P=N_0(\rho+S)$. Then $\sqrt S\,a_y e^{ik_0x-i\omega t}$ and $N^0_y=N_0\delta_{y1}$ solve every site equation for every $\rho,S>0$ and $4\mid L$. $S$ is the stimulated carrier depletion at the pumped site. The other boundary is unpumped. Holding the pump per site fixed while increasing $L$ increases the total pump.

The pumped-row power fraction is $154529/196009$, and the normalized bond current $a^\dagger H'(k_0)a/(a^\dagger a)=-75664/196009$. The four-step bulk transfer trace gives the bulk condition $E^4-8E^2+4=2\cos(4k)+2\cos(4k_y)$. The lowest passive strip energy in $(-2.46,-2.45)$ and $\omega$ are in the negative bulk gap. The passive half-plane wave at $E=-\sqrt6$ has first cell $(1,\sqrt6-2,5-2\sqrt6,0)$, repeated with multiplier $-(5-2\sqrt6)$. Its truncated residual has norm below $0.102$. The other passive strip energies are more than $1.87$ away, giving squared overlap above $0.997$ with the lowest strip eigenspace. Under the rank-one perturbation $H+t\chi\Pi,\ 0\le t\le1$, the passive normal-matrix spectral disks of radius $|\chi|<0.41$ isolate this lowest eigenvalue. Its disk contains $\omega+i\ell$ at $t=1$. These checks identify the edge origin and circulation of the finite-strip mode. [Primary edge dispersion, Fig. 1](https://arxiv.org/pdf/2101.11737)

### Fourier decomposition

Now divide optical fluctuations by $\sqrt S$ and all four carrier fluctuations by $N_0$. Define $\Gamma=b-iv$ and $F(k)=-i[H(k)-\omega I]-\ell I+\Gamma\Pi$. In the growth convention $e^{\lambda t}$, the coupled block is

$$
 M_9(q)=\begin{pmatrix}
 F(k_0+q)&0&\Gamma e\\
 0&\overline{F(k_0-q)}&\bar\Gamma e\\
 -S e^T&-S e^T&-(\rho+S)
 \end{pmatrix}.
$$

Each of the three off-edge carriers drives its own optical row by $\Gamma a_y$ and its conjugate. Its own row has only the diagonal $-\rho-S|a_y|^2<0$. Appending those carriers gives a block triangular matrix accounting for all $12L$ real dimensions after complexification. The verifier differentiates both site field equations and the carrier equations with a formal Bloch multiplier $w,w^{-1}$ for the neighboring cells. It checks the entire $12\times12$ Laurent matrix identity for symbolic $w,\rho,S$. At $q=0$ the tangent $(ia,-i\bar a,0)$ generates uniform optical phase.

Let $p_\pm$ denote the two optical characteristic polynomials and $m_\pm$ their edge principal minors. Eliminating the coupled carrier, then continuing the resulting polynomial identity through optical zeros, yields

$$
 D(\lambda,q)=(\lambda+\rho+S)p_+p_-+
 S(\Gamma m_+p_-+\bar\Gamma p_+m_-).
$$

Two four-row continuants construct $D$. On writing $c=\cos q$ and reducing $\sin^2q=1-c^2$, its unique form is $A(\lambda,c)+i\sin q\,B(\lambda,c)$, with real coefficients affine in $(\rho,S)$. Independent direct matrix characteristic polynomials check the construction. The third verifier uses rational and Gaussian-rational polynomials, exact real-root isolation, and closed intervals with dyadic endpoints rounded outward to a grid of $2^{-220}$. [Exact and interval verifier](r3_verify.py) · [Full replay output](../check_output.txt)

## The two pump controls at $L=4$

The pump ratio $P/(\rho N_0)$ is relative to the onset of the designated wave. On the normalized path $S=\rho$ this ratio is 2. On the absolute path $P=N_0,\ S=1-\rho$ and the pumped carrier's linearized decay $\rho+S$ is 1. Slower bare carrier relaxation means smaller $\rho$.

| Control and domain | $\rho_c$ | Positive crossing frequency $\Omega/J$ | $d\operatorname{Re}\lambda/d\rho$ in hopping units | Stable modulo phase |
|---|---|---|---|---|
| Normalized, $\rho>0$ | $(0.394181621174,0.394181621175)$ | $(4.920614126154,4.920614126155)$ | $(-0.054382,-0.054381)$ | $\rho>\rho_c$ |
| Absolute, $0<\rho<1$ | $(0.618769524604,0.618769524605)$ | $(4.919065505166,4.919065505167)$ | $(0.049571,0.049572)$ | $\rho<\rho_c$ |

After removing one exact phase factor at $q=0$, use the real monic polynomial $p$ in each self-conjugate sector. At $q=\pi/2$ use the product with its coefficient conjugate. Every imaginary-axis crossing is a zero of $p(0)\Delta_{n-1}(p)$, where $\Delta_{n-1}$ is the penultimate Hurwitz determinant and $n=\deg p$. The first factor detects zero frequency. To see the opposite-pair test directly, let $a_j$ be the descending coefficients of $p$, extended by zero. With zero-based indices the Hurwitz minor has entries $a_{2j-i+1}$. At an opposite nonzero pair $\pm\lambda$, it annihilates the vector $(\lambda^{-2j})_{j=0}^{n-2}$ because the even and odd coefficient sums vanish separately. The test can have extraneous candidates, so existence and direction are checked separately. Along each path the characteristic coefficients have rate degree at most $d=1$, or $2$ for the conjugate product. Exact interpolation at $dn+1$ integers reconstructs the entire test polynomial.

In sectors $0,\pi/2,\pi$ its degrees are $8,35,9$ for normalized pump and $7,31,8$ for absolute pump. Each path has exactly one real candidate in its physical domain, a simple test-polynomial zero at $q=\pi$. Write the original $q=\pi$ polynomial as $a_0(\lambda)+\rho a_1(\lambda)$. Isolating the positive real zeros of $\operatorname{Im}[a_0(it)\overline{a_1(it)}]$, with the common-zero and denominator checks in the verifier, gives exactly one admissible positive frequency. Interval evaluation of $-\partial_\rho D/\partial_\lambda D$ proves simplicity and gives the slopes above. Nonnegative coefficients along the two rate paths give $p(x)>0$ for $x>0$ in this sector. The growing roots on each unstable side remain a nonreal pair.

For the independent half-plane counts, map the right half-plane to the open unit disk by $\lambda=\sigma(1+z)/(1-z)$, $\sigma>0$. For ascending coefficients $f_0,\ldots,f_n$, set $f^\#(z)=z^n\overline{f(1/\bar z)}$. When $|f_n|>|f_0|$, the polynomial $(\bar f_n f-f_0 f^\#)/z$ has one fewer disk zero. This follows on the unit circle by Rouché's theorem. A boundary zero would survive every transform, which is excluded by reaching a nonzero constant. When $|f_n|<|f_0|$, reverse-conjugate first and complement the count. All steps used here decide strict inequalities. The counts for $q=0,\pi/2,\pi$ are $(0,0,2)$ and $(0,0,0)$ at normalized rates $1/4,1/2$, then $(0,0,0)$ and $(0,0,2)$ at absolute rates $1/2,3/4$. Monicity, continuity and complete marginality tests extend these counts to both open sides.

## Vacuum turn-on and coexisting waves

At zero light, the pumped density is $nN_0=P/\rho$. All vacuum carrier perturbations decay at $-\rho$. For each of the four physical momenta, vary the optical on-site coefficient $n\Gamma$, isolate the marginal density and frequency, and count optical roots on both sides. The first threshold is $n\in(0.931555278928,0.931555278929)$ at $k=-\pi/2$. At $n=0.93$ all sectors decay. At $0.94$ exactly one optical root grows in that sector, and it still grows at $n=1$.

The same calculation identifies **every single-momentum monochromatic branch with clamped ratio $0<n_*\le2$** on this $L=4$ device. At a vacuum marginal root $it_*$ in the designated rotating frame, the new oscillation has frequency $\omega_*=\omega-t_*$. Its resolvent column construction uses $H(k),\omega_*$ and susceptibility $n_*\chi$. At pump $P$ its illuminated-row intensity is $S_*=P/(n_*N_0)-\rho$, so it exists when $S_*>0$. Conversely the unpumped densities vanish in any such wave. The field on the pumped row must be nonzero by the open transverse recurrence. The rank-one optical marginality equation then recovers its clamp. The only four admissible roots are listed below.

| Lasing momentum $k$ | Clamp $n_*$, rounded | At the common point | At the normalized crossing | At the absolute crossing |
|---|---:|---|---|---|
| $-\pi/2$ | 0.931555279 | $(0,0,0)$ | $(0,0,0)$ | $(0,0,0)$ |
| $+\pi/2$, designated | 1 exactly | $(0,0,0)$ | one marginal pair at $\pi$ | one marginal pair at $\pi$ |
| $\pi$ | 1.079521496 | $(0,1,0)$ | $(0,1,0)$ | $(0,1,0)$ |
| $0$ | 1.667816190 | $(0,2,2)$ | $(0,2,2)$ | below onset |

Triples are right-half-plane counts at disturbance $q=0,\pi/2,\pi$ relative to **that wave**. The $-\pi/2$ disturbance is fixed by conjugation. Each zero triple means strict decay after removing the single phase eigenvalue. The calculation encloses each actual algebraic clamp and $\omega_*$, reconstructs its own saturated optical/carrier determinant, then applies interval disk counts. At the common pump the earlier-onset wave has $S_*\in(0.573473,0.573474)$ and the designated wave has $S=1/2$. Both have strictly decaying transverse disturbances and distinct local basins. Their capture probabilities, basin boundaries, and stability of other spatially modulated solutions remain open. The competitor counts in the table apply at the three specified operating points. [Enclosures, intensities and complete counts](../check_output.txt)

## Local nonlinear bifurcation

At each crossing there is one simple pair $\pm i\Omega$ on the optical-phase quotient, with the remaining eigenvalues strictly in the left half-plane. To compute the cubic coefficient, restrict to envelopes $a+m+(-1)^x d$ in the rotating frame and to zero off-edge carrier densities. These conditions define an invariant space. It contains the critical eigenspace, and products of the critical Fourier harmonics have only uniform or alternating parity. All other transverse eigenvalues have already been counted in the full system. The optical envelopes here are divided by $\sqrt S$, and $d$ is the alternating amplitude in a single cell.

Use real coordinates $(X_1,\ldots,X_4,Y_1,\ldots,Y_4,h)$ with $h=\delta N_1/N_0$. The only nonlinear optical contribution at a cell is $\Gamma h(X_1+iY_1)e$. The nonlinear carrier contribution is

$$
 -S(X_1^2+Y_1^2)-2S h X_1-S h(X_1^2+Y_1^2).
$$

Write $B_2,B_3$ for the symmetric second and third derivatives, so their Taylor divisors are $2!,3!$. The program checks their diagonal polarizations against these original site equations. Let $A_0,A_\pi$ be the real uniform and alternating linear blocks. Let $J_o(X,Y,h)=(-Y,X,0)$ and $G=(-\operatorname{Im}a,\operatorname{Re}a,0)$. Fix phase by a row $l$ with $lG=1,\ lm=0$, and put $\mathcal P=I-Gl$. In the sliced rotating frame $\dot\theta=l f_m/(1+lJ_o m)$, so the alternating optical derivative includes $-\dot\theta J_o d$.

Choose a right eigenvector $u$ of $A_\pi$ at $i\Omega$ with $u_h=1$ in the unnormalized alternating cell amplitude. The bilinear left row $p$ obeys $p A_\pi=i\Omega p,\ pu=1$. Both are obtained by interval inversion of the optical subblock, using the established characteristic root for the remaining scalar equation. Write $b_{20}=B_2(u,u),\ b_{11}=B_2(u,\bar u)$. The quadratic uniform responses are

$$
 h_{20}=(2i\Omega I-\mathcal P A_0)^{-1}\mathcal P b_{20},\qquad
 h_{11}=(-\mathcal P A_0+Gl)^{-1}\mathcal P b_{11}.
$$

The rank-one term makes the zero-frequency solve invertible on the full coordinate list while preserving the solve in $lm=0$. Put $\eta_{jk}=l(b_{jk}+A_0 h_{jk})$. With the standard Hopf coefficient convention, the real number tested is

$$
 l_1=\frac{1}{2\Omega}\operatorname{Re}\,p\big[
 B_3(u,u,\bar u)+B_2(\bar u,h_{20})+2B_2(u,h_{11})
 -\eta_{20}J_o\bar u-2\eta_{11}J_o u\big].
$$

Here $B_2(x,y)$ and $B_3(x,y,z)$ are obtained by polarization of the displayed site nonlinearities. The half-sum and half-difference of the even and odd cell equations give the uniform and alternating components. The final two terms account for reconstructing the common optical phase. We evaluated the formula in two smooth phase sections, the optical adjoint section $lA_0=0$ and the section $\operatorname{Im}m_1=0$. In the second section $lA_0$ contributes to the quadratic responses and phase velocities. Every pivot and normalization denominator excludes zero. The two enclosures overlap and each has width below $10^{-24}$ before decimal display. [Kuznetsov, *Elements of Applied Bifurcation Theory*, 2nd ed., Eq. (5.62)](https://www.ma.ic.ac.uk/~dturaev/kuznetsov.pdf) · [Implementation and phase reconstruction](r3_verify.py)

| Control | Certified $l_1$, $u_h=1$ | Nearby unstable periodic orbit on the quotient |
|---|---|---|
| Normalized | $(0.06742991,0.06742992)$ | $\rho>\rho_c$, sufficiently near |
| Absolute | $(0.10995984,0.10995985)$ | $\rho<\rho_c$, sufficiently near |

In the original dimensionless time, with $d=z u+\bar z\,\bar u+\cdots$ and $r=|z|$, the radial equation has linear coefficient $\operatorname{Re}\lambda(\rho)$ and cubic coefficient $\Omega l_1$ at threshold. Positive $l_1$ therefore gives an unstable small cycle where $\operatorname{Re}\lambda<0$. The designated equilibrium is nonlinearly unstable at the threshold itself. A local periodic modulation on the quotient lifts to a relative periodic motion of the optical field. The cubic result gives its side and radial instability. The remote attractor, a hysteresis interval, or the outcome of a sweep through either transition requires further analysis.

## Complete momentum classification at $\rho=S=1/2$

For $0<q<\pi$, substitute $\lambda=i\sin q\,t$. Split $D=E(t,c)+i\sin q\,O(t,c)$ with real polynomial $E,O$. Every marginal root gives a zero of $\operatorname{Res}_t(E,O)$. Its degree bound in $c$ is 136 from the two bidegrees. Exact integer samples $c=2,\ldots,138$ determine it by interpolation, with an additional equality checked at $-3$. After removal of $(c+1)^{32}(c-1)^{33}$ the primitive polynomial has degree 63. Its only real roots in $(-1,1)$ are simple, in the following intervals:

| Root | Isolating interval for $c=\cos q$ |
|---|---|
| $c_1$ | $(-0.987554408047,-0.987554408046)$ |
| $c_2$ | $(-0.792475241902,-0.792475241901)$ |
| $c_3$ | $(0.880122487148,0.880122487149)$ |

In increasing order of $c$, rational circle witnesses $-255/257,-15/17,0,12/13$ give **0, 1, 0, 1** growing roots per sector. Thus the growing intervals are $(c_1,c_2)$ and $(c_3,1)$. The adjacent counts differ at each candidate, proving all three are actual crossings. The leading coefficient of $O$ is a nonzero constant times $(1-c^2)^4$. It stays nonzero in the interior. A multiple common root or two distinct common roots would give a resultant zero of order at least two. Each interior boundary therefore carries one simple marginal eigenvalue. Check $q=0,\pi$ separately. The uniform mode has precisely its phase zero and the $\pi$ block strictly decays. For $q<0$, conjugation gives the same counts.

| $L$ | Growing roots per $q=2\pi j/L$, $j=0,\ldots,L/2$ | Growing physical modulation |
|---:|---|---|
| 4 | $0,0,0$ | none |
| 8 | $0,0,0,0,0$ | none |
| 12 | $0,0,0,0,0,1,0$ | one conjugate pair at $q=\pm5\pi/6$ |

At $L=12,\ q=\pi/6$, shifted interval disk counts put the spectral abscissa in $(-0.007707918,-0.007707917)J$. At $q=5\pi/6$, a Taylor bound about the rational center gives one root in $|\lambda-(0.003395983-4.579930240i)|<10^{-9}$ in hopping units. On that circle the bound for the constant and higher terms divided by the lower bound for the linear term is below $0.47460$. Both checks enclose $\sqrt3$ by integer square root. For every compatible $L\ge16$, $c_3<\cos(\pi/8)\le\cos(2\pi/L)<1$. Exactly one root of the positive fundamental block grows. This proves the finite-size assertion without extrapolating a small-$q$ series.

## Long waves at every fixed positive carrier rate and stimulated depletion on this branch

At $(\lambda,q)=(0,0)$, $D=0$ and $D_\lambda=(36328825937/158237696)S>0$. The phase zero is algebraically simple. In the cosine representation above, set $\lambda=k_1q+k_2q^2+\cdots$. Evaluate all the following derivatives at $(\lambda,c)=(0,1)$:

$$
 k_1=-i B/A_\lambda,\qquad
 k_2=-\big(A_{\lambda\lambda}k_1^2/2-A_c/2+iB_\lambda k_1\big)/A_\lambda .
$$

The three affine coefficient polynomials for $1,\rho,S$ give the identities

$$
 k_1=\frac{11336247440}{36328825937}\,i,\qquad
 k_2=
 \frac{16098335951350187232655900661799+
       1105058718802458827193749980160\,\rho/S}
      {47946188459511783452809166931953}>0 .
$$

Analyticity of $D$ and the simple zero give a local analytic eigenvalue at each fixed $(\rho,S)$. The real site Jacobian gives $\lambda(-q)=\overline{\lambda(q)}$ for that branch. Hence $\operatorname{Re}\lambda=k_2 q^2+O_{\rho,S}(q^4)$. For each fixed positive pair an $\epsilon>0$ exists such that the remainder has magnitude below $k_2q^2/2$ for $0<|q|<\epsilon$. This proves eventual growth of $q=2\pi/L$ along $4\mid L$. Width stays four. The proof supplies a finite onset bound at the common point only. Simplicity degenerates at $S=0$, and joint parameter or width limits require new estimates.

## What the noise coefficient measures

Prepare the designated wave in a finite device where it is transversely stable. In the **physical** optical field, prescribe independent additive Gaussian white noises of variance $2D\,dt$ per real quadrature, per site, with zero carrier noise. There are eight optical quadratures per cell. Rotation preserves isotropic covariance. The optical coordinates used in the linearization are divided by $\sqrt S$, and the phase coordinate uses the average of the $L$ cells.

There is a direct adjoint construction. The complex symmetric matrix $F(k_0)$ annihilates $a$. Take the left optical rows $\alpha a^T,\overline{\alpha a}^T$, with $\operatorname{Re}(\alpha\Gamma)=0$ and $2\operatorname{Re}(i\alpha\,a^Ta)=1$. The four carrier entries are $2\operatorname{Re}(\alpha\Gamma a_y^2)/(\rho+S|a_y|^2)$. The pumped one is zero and the three dark-row entries are nonzero. The checker verifies the full left equation and unit pairing with the phase tangent for symbolic $\rho,S$. The real optical covector at row $y$ is $(2\operatorname{Re}(\alpha a_y),-2\operatorname{Im}(\alpha a_y))$. Its total squared norm is

$$
 C_\phi=\frac{1850358049671449802770}{1319783593960843927969}.
$$

For the **projected linear phase**,
$\operatorname{Var}[\phi(t+\tau)-\phi(t)]=2D_\phi|\tau|$, $D_\phi=DC_\phi/(LS)$. On the stable $L=4,\ S=1/2$ wave, $D_\phi=0.701008126688D$ to the shown precision. The phase factor $e^{i\phi}$ has correlation $e^{-D_\phi|\tau|}$, $1/e$ time $1/D_\phi$, and Lorentzian angular-frequency FWHM $2D_\phi$. Its calculation conditions on a particular prepared branch. Coexistence already gives two possible monochromatic states at this finite pump.

The nonlinear output requires a specified collected field and its full two-time correlation. Carrier or site-dependent noise, switching between basins, and fluctuations of the post-instability state enter that observable. Determining an asymptotic exponent requires a stationary state or ensemble, a disorder law, a pump-scaling rule, and control of noise-strength, observation-time and perimeter limits. The large-width limit and helical sector mixing are also outside the calculation. [Amelio and Carusotto, adjoint linewidth theory](https://arxiv.org/pdf/2110.04611) · [Topological-laser coherence and finite-size crossover](https://arxiv.org/pdf/1911.10437)

## Physical interpretation and relation to prior work

Loirette-Pelous, Amelio, Seclì and Carusotto introduced the field/carrier cylinder used here and studied its collective excitations, competing edge modes and finite-wavevector instabilities. Longhi, Kominis and Kovanis demonstrated carrier-driven instabilities in a class-B microring array and studied normalized excess pump. The present calculation certifies the two control-dependent boundaries, their nonlinear criticality and the perimeter classification for one tuned wave. [Governing model and fluctuation theory](https://arxiv.org/pdf/2101.11737) · [Class-B microring simulations, Eq. (8) and Fig. 4](https://arxiv.org/pdf/1804.06553)

The catalog's roadmap calls for a multimode description of emission coherence. Its progress reference treats lasing in a higher-order multipole lattice with corner and edge modes. Amelio and Carusotto studied coherence and a finite-size crossover using saturable edge gain. Here the stipulated noise drives a dynamical-carrier branch that eventually becomes unstable. A linewidth exponent for a nonlinear stationary field would require characterizing what is lasing beyond that instability. [Roadmap, Sec. 11, p. 56](https://arxiv.org/pdf/2201.06315) · [Multipole laser](https://arxiv.org/pdf/2606.31067) · [Coherence of topological lasers](https://arxiv.org/pdf/1911.10437)

In a matched four-row periodic device one could seed the designated momentum, impose a weak alternating perturbation on the four pumped sites and measure the decay or growth of its beat near $4.92J$ as the carrier rate is swept. The tables give both the frequency and the signed change in the growth rate for each pump control. A startup measurement can instead select the lower-threshold wave. Quantitative comparison with a fabricated device requires its pump profile, hopping, carrier response, gain bandwidth, loss and outcoupling.

## Computational checks

The three programs build their matrices from the model. The first counts growing roots by Routh tables. The second differentiates the real-space equations, eliminates the marginal frequency by a resultant, and checks the long-wave and finite-size claims by an alternative construction. The third checks the symbolic Bloch Jacobian, computes the complete angular resultant and performs the nonlinear calculation in two phase sections. None uses a previous verifier's output as numerical input. Coarse isolation targets in the earlier programs and trial centers in the last are verified by exact or outward-rounded bounds. The mathematical checks are reproducible offline. [First verifier](verify.py) · [Second verifier](r2_replay.py) · [Third verifier](r3_verify.py) · [Run instructions](../README.md) · [Full stdout](../check_output.txt)
